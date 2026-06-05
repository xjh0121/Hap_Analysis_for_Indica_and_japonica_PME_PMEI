# ============================================================================
# 09_plot_LDheatmaps.R
# Batch LD heatmap PDFs for all genes across Japonica/Indica
# Uses geneHapR::plot_LDheatmap() — requires RAW hapResult (not hapSummary)
#
# Because plot_LDheatmap needs per-site genotype data, we re-extract raw
# hapResult from VCFs (filter_vcf → vcf2hap, skipping hap_summary).
# Architecture: Family → Subpop (VCF once) → Gene (filter, hap, LD, write)
# ============================================================================

library(geneHapR)

# ---- vcfR compatibility patch ----
patched_fn <- function(vcf, allS_new, REF, ALT, ALLELE, POS) {
    gt <- vcfR::extract_gt_tidy(vcf, format_fields = "GT")
    if ("VariantKey" %in% colnames(gt)) {
        colnames(gt)[colnames(gt) == "VariantKey"] <- "Key"
    }
    hap <- tidyr::pivot_wider(data = gt, id_cols = .data$Key,
        names_from = .data$Indiv, values_from = .data$gt_GT_alleles)
    hap <- hap[, colnames(hap) != "Key"]
    hap <- as.matrix(hap)
    rownames(hap) <- POS
    hap[hap == "."] <- "N/N"
    hap[is.na(hap)] <- "N/N"
    nr <- nrow(hap)
    indel_probe <- vcfR::is.indel(vcf)
    biallelic_probe <- vcfR::is.biallelic(vcf)
    for (l in seq_len(nr)) {
        if (biallelic_probe[l]) {
            if (indel_probe[l])
                allS_new <- update_allS(allS_new, REF = REF[l], ALT = ALT[l])
        } else {
            allS_new <- update_allS(allS_new, REF = REF[l], ALT = ALT[l])
        }
    }
    hap <- gsub(pattern = "|", replacement = "/", x = hap, fixed = TRUE) %>%
        t() %>% toupper()
    for (i in seq_len(ncol(hap))) {
        hap[, i] <- allS_new$all[hap[, i]]
    }
    return(list(hap = hap, allS_new = allS_new))
}
environment(patched_fn) <- asNamespace("geneHapR")
assignInNamespace("vcf2hap_data", patched_fn, "geneHapR")
message(">>> geneHapR patched\n")

# ---- Paths ----
work_dir  <- "E:/Claude_Work"
raw_dir   <- file.path(work_dir, "raw_data")
fig_root  <- file.path(work_dir, "results", "Figures", "LDheatmaps")

# ---- Load GFF (once) ----
gff_file <- file.path(raw_dir, "osa1_r7.all_models.gff3.gz")
message(">>> Loading GFF: ", basename(gff_file))
gff <- import_gff(gff_file)
gff$Name[is.na(gff$Name)] <- ""
message(">>> GFF loaded.\n")

# ---- Build gene coordinate DB ----
csv2gff_chr <- function(x) {
  paste0("Chr", as.integer(gsub("chr", "", x, fixed = TRUE)))
}
gene_db <- do.call(rbind, lapply(
  list(PME = "PME_info.csv", PMEI = "PMEI_info.csv"),
  function(f) {
    df <- read.csv(file.path(raw_dir, f),
                   header = FALSE,
                   col.names = c("GeneName", "Chr", "Start", "End", "LocusID"),
                   stringsAsFactors = FALSE)
    df$Family  <- sub("_info\\.csv$", "", f)
    df$ChrGFF  <- csv2gff_chr(df$Chr)
    df
  }
))
message(sprintf(">>> Gene DB: %d entries\n", nrow(gene_db)))

# ---- Define families & subpops ----
families <- c("PME", "PMEI")
subpops  <- c("Japonica", "Indica")

# ---- Counters ----
n_ok    <- 0L
n_low   <- 0L   # insufficient sites (< 2)
n_skip  <- 0L   # other errors

# ---- Outer loop: families ----
for (family in families) {
  message("========== Family: ", family, " ==========")

  # Subset gene DB for this family
  fam_genes <- gene_db[gene_db$Family == family, ]

  # ---- Middle loop: subpopulations ----
  for (subpop in subpops) {
    message(sprintf("  ---- Subpop: %s ----", subpop))

    # Import VCF once per subpop
    vcf_file <- file.path(raw_dir, subpop, paste0(subpop, "_QC.vcf.gz"))
    vcf <- tryCatch(
      import_vcf(vcf_file),
      error = function(e) {
        message(sprintf("  !! VCF load failed for %s: %s", subpop, e$message))
        return(NULL)
      }
    )
    if (is.null(vcf)) next

    # Patch CHROM to GFF style
    vcf@fix[, 1] <- paste0("Chr", vcf@fix[, 1])
    message(sprintf("  VCF loaded. Variants: %d", nrow(vcf)))

    # ---- Inner loop: genes ----
    for (i in seq_len(nrow(fam_genes))) {
      gene_name <- fam_genes$GeneName[i]
      chr_gff   <- fam_genes$ChrGFF[i]
      pos_start <- fam_genes$Start[i]
      pos_end   <- fam_genes$End[i]
      gene_id   <- fam_genes$LocusID[i]

      # Prepare output
      out_dir <- file.path(fig_root, family, subpop)
      out_pdf <- file.path(out_dir, paste0(gene_name, "_LDheatmap.pdf"))

      # ---- Core: filter → hap → check sites → LD plot ----
      result <- tryCatch({

        # 1) Filter VCF to CDS region
        vcf_filt <- filter_vcf(
          vcf, gff   = gff,
          mode       = "both",
          Chr        = chr_gff,
          start      = pos_start,
          end        = pos_end,
          type       = "CDS",
          geneID     = gene_id
        )

        # 2) Convert to raw hapResult (NO hap_summary!)
        hapRaw <- vcf2hap(vcf_filt, hetero_remove = TRUE, na_drop = TRUE)

        # 3) Guard: LD needs >= 2 variant sites
        # hapResult has 4 metadata rows + n haplotype rows; variant cols = ncol - 2
        n_sites <- ncol(hapRaw) - 2
        if (n_sites < 2) {
          rm(vcf_filt, hapRaw)
          gc()
          return("LOW_SITES")
        }

        # 4) Plot & save
        dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
        pdf(out_pdf, width = 8, height = 8)
        plot_LDheatmap(
          hap     = hapRaw,
          add.map = TRUE,
          gff     = gff,
          Chr     = chr_gff,
          start   = pos_start,
          end     = pos_end
        )
        dev.off()

        # 5) Clean
        rm(vcf_filt, hapRaw)
        gc()

        out_pdf  # success

      }, error = function(e) {
        message(sprintf("     !! SKIP %s / %s: %s", gene_name, subpop, e$message))
        if (names(dev.cur()) != "null device") dev.off()
        suppressWarnings({
          if (exists("vcf_filt")) rm(vcf_filt, inherits = TRUE)
          if (exists("hapRaw"))   rm(hapRaw,   inherits = TRUE)
        })
        gc()
        return("ERROR")
      })

      if (identical(result, "LOW_SITES")) {
        n_low <- n_low + 1L
        message(sprintf("     [LOW] %s: < 2 variant sites, LD skipped", gene_name))
      } else if (identical(result, "ERROR")) {
        n_skip <- n_skip + 1L
      } else {
        n_ok <- n_ok + 1L
        message(sprintf("     [OK] %s", result))
      }

    } # end gene loop

    # Drop VCF before next subpop
    rm(vcf)
    gc()
    message(sprintf("  ---- Finished %s ----\n", subpop))

  } # end subpop loop
} # end family loop

# ---- Final report ----
message(sprintf(
  "\n>>> Done.  PDFs: %d  |  Low-sites skipped: %d  |  Errors: %d  |  Total genes: %d",
  n_ok, n_low, n_skip, n_ok + n_low + n_skip))
message("    Figures saved under: ", fig_root)
