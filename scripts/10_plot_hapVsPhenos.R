# ============================================================================
# 10_plot_hapVsPhenos.R
# Batch phenotype-association plots for all genes × Japonica/Indica
# Uses geneHapR::hapVsPhenos() — requires RAW hapResult (not hapSummary)
#
# Architecture: Family → Subpop (VCF once) → Gene (filter, hap, pheno, write)
# minAcc = 4 : haplotype groups with < 4 individuals excluded from stats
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
fig_root  <- file.path(work_dir, "results", "Figures", "PhenoAssociation")

# ---- Load GFF (once) ----
gff_file <- file.path(raw_dir, "osa1_r7.all_models.gff3.gz")
message(">>> Loading GFF: ", basename(gff_file))
gff <- import_gff(gff_file)
gff$Name[is.na(gff$Name)] <- ""
message(">>> GFF loaded.\n")

# ---- Import phenotype data (once) ----
# Use id_name (C001, C002...) as row names to match haplotype accessions
pheno_file <- file.path(raw_dir, "520_phenos.csv")
message(">>> Importing pheno: ", basename(pheno_file))
pheno <- import_AccINFO(pheno_file, sep = ",", na.strings = "NA",
                        row.names = "id_name")
message(sprintf(">>> Pheno: %d samples, %d traits (%s)\n",
                nrow(pheno), ncol(pheno),
                paste(colnames(pheno), collapse = ", ")))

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
message(sprintf(">>> Gene DB: %d entries\n\n", nrow(gene_db)))

# ---- Define families & subpops ----
families <- c("PME", "PMEI")
subpops  <- c("Japonica", "Indica")

# ---- Counters ----
n_ok   <- 0L
n_skip <- 0L

# ---- Outer loop: families ----
for (family in families) {
  message("========== Family: ", family, " ==========")
  fam_genes <- gene_db[gene_db$Family == family, ]

  # ---- Middle loop: subpopulations ----
  for (subpop in subpops) {
    message(sprintf("  ---- Subpop: %s ----", subpop))

    # Import VCF once per subpop
    vcf_file <- file.path(raw_dir, subpop, paste0(subpop, "_QC.vcf.gz"))
    vcf <- tryCatch(
      import_vcf(vcf_file),
      error = function(e) {
        message(sprintf("  !! VCF load failed: %s", e$message))
        return(NULL)
      }
    )
    if (is.null(vcf)) next

    vcf@fix[, 1] <- paste0("Chr", vcf@fix[, 1])
    message(sprintf("  VCF loaded. Variants: %d", nrow(vcf)))

    # ---- Inner loop: genes ----
    for (i in seq_len(nrow(fam_genes))) {
      gene_name <- fam_genes$GeneName[i]
      chr_gff   <- fam_genes$ChrGFF[i]
      pos_start <- fam_genes$Start[i]
      pos_end   <- fam_genes$End[i]
      gene_id   <- fam_genes$LocusID[i]

      out_dir <- file.path(fig_root, family, subpop)
      dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

      # ---- Core pipeline ----
      result <- tryCatch({

        # 1) Filter VCF → CDS of this gene
        vcf_filt <- filter_vcf(
          vcf, gff   = gff,
          mode       = "both",
          Chr        = chr_gff,
          start      = pos_start,
          end        = pos_end,
          type       = "CDS",
          geneID     = gene_id
        )

        # 2) Raw hapResult (no summary)
        hapRaw <- vcf2hap(vcf_filt, hetero_remove = TRUE, na_drop = TRUE)

        # 3) Run phenotype association (one multi-page PDF per gene)
        #    minAcc=4 : groups with <4 members excluded from ANOVA/t-test
        hapVsPhenos(
          hap               = hapRaw,
          pheno             = pheno,
          hapPrefix         = "H",
          title             = gene_name,
          minAcc            = 4,
          outPutSingleFile  = TRUE,
          filename.surfix   = "pdf",
          filename.prefix   = file.path(out_dir, gene_name),
          width             = 10,
          height            = 8
        )

        # 4) Clean
        rm(vcf_filt, hapRaw)
        gc()

        file.path(out_dir, paste0(gene_name, ".pdf"))

      }, error = function(e) {
        message(sprintf("     !! SKIP %s / %s: %s", gene_name, subpop, e$message))
        if (names(dev.cur()) != "null device") dev.off()
        suppressWarnings({
          if (exists("vcf_filt")) rm(vcf_filt, inherits = TRUE)
          if (exists("hapRaw"))   rm(hapRaw,   inherits = TRUE)
        })
        gc()
        return(NULL)
      })

      if (!is.null(result)) {
        n_ok <- n_ok + 1L
        message(sprintf("     [OK] %s", result))
      } else {
        n_skip <- n_skip + 1L
      }

    } # end gene loop

    rm(vcf)
    gc()
    message(sprintf("  ---- Finished %s ----\n", subpop))

  } # end subpop loop
} # end family loop

# ---- Final report ----
message(sprintf(
  "\n>>> Done.  PDFs: %d  |  Skipped: %d  |  Total genes: %d",
  n_ok, n_skip, n_ok + n_skip))
message("    Figures saved under: ", fig_root)
