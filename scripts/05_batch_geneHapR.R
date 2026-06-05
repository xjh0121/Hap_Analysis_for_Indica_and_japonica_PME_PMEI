# ============================================================================
# 05_batch_geneHapR.R
# Batch haplotype analysis for PME/PMEI gene families across Japonica/Indica
# Uses geneHapR package for VCF-based haplotype extraction
#
# Loop structure (optimised for memory & I/O):
#   Family → Subpopulation (VCF read ONCE here) → Gene (filter, hap, write)
# Only one VCF in memory at a time; each gene result is rm()+gc() immediately.
# ============================================================================

library(geneHapR)

# ---------------------------------------------------------------------------
# Patch: vcfR >= 1.15 renamed extract_gt_tidy col "Key" -> "VariantKey"
# geneHapR's internal vcf2hap_data still expects "Key" — fix or pivot_wider fails
# ---------------------------------------------------------------------------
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
message(">>> geneHapR::vcf2hap_data patched for vcfR >= 1.15 compatibility\n")

# ---- Paths ----
work_dir  <- "E:/Claude_Work"
raw_dir   <- file.path(work_dir, "raw_data")
res_dir   <- file.path(work_dir, "results", "Haplotype")

# ---- Import GFF annotation (once, outside all loops) ----
gff_file <- file.path(raw_dir, "osa1_r7.all_models.gff3.gz")
message(">>> Importing GFF annotation from: ", gff_file)
gff <- import_gff(gff_file)
# Fix: replace NAs in Name column to prevent str_detect() → NA in filter_vcf
gff$Name[is.na(gff$Name)] <- ""
message(">>> GFF import done. (Name NAs patched)\n")

# ---- Define families and subpopulations ----
families <- c("PME", "PMEI")
subpops  <- c("Japonica", "Indica")

# ---- Helper: convert CSV chromosome "chr01" -> GFF/VCF style "Chr1" ----
csv2gff_chr <- function(x) {
  # "chr01" -> 1 -> "Chr1";  "chr12" -> 12 -> "Chr12"
  paste0("Chr", as.integer(gsub("chr", "", x, fixed = TRUE)))
}

# ---- Outer loop: gene families ----
for (family in families) {
  message("========== Family: ", family, " ==========")

  # Read gene info CSV (no header)
  info_file <- file.path(raw_dir, paste0(family, "_info.csv"))
  gene_info <- read.csv(
    info_file,
    header       = FALSE,
    col.names    = c("GeneName", "Chr", "Start", "End", "LocusID"),
    stringsAsFactors = FALSE
  )
  message("Loaded ", nrow(gene_info), " genes from ", basename(info_file))

  # ---- Middle loop: subpopulations (VCF read ONCE per subpop) ----
  for (subpop in subpops) {
    message(sprintf("  ---- Subpopulation: %s ----", subpop))

    # Import VCF for this subpopulation (single read)
    vcf_file <- file.path(raw_dir, subpop, paste0(subpop, "_QC.vcf.gz"))
    vcf <- tryCatch(
      import_vcf(vcf_file),
      error = function(e) {
        message(sprintf("  !! Failed to load VCF for %s: %s", subpop, e$message))
        return(NULL)
      }
    )
    if (is.null(vcf)) next

    # Harmonise chromosome names: VCF uses "1", GFF uses "Chr1"
    # Patch VCF CHROM to "Chr1" style so filter_vcf(type) GSoverlaps match
    vcf@fix[, 1] <- paste0("Chr", vcf@fix[, 1])
    message(sprintf("  VCF loaded & chr names patched. Variants: %d", nrow(vcf)))

    # ---- Inner loop: genes ----
    for (i in seq_len(nrow(gene_info))) {
      gene_name <- gene_info$GeneName[i]
      chr_gff   <- csv2gff_chr(gene_info$Chr[i])   # "chr01" -> "Chr1"
      pos_start <- gene_info$Start[i]
      pos_end   <- gene_info$End[i]
      gene_id   <- gene_info$LocusID[i]

      # Wrap core analysis in tryCatch — single-gene failure must not kill the batch
      result <- tryCatch({

        # 1) Filter VCF to CDS region of this gene
        vcf_filt <- filter_vcf(
          vcf, gff   = gff,
          mode       = "both",
          Chr        = chr_gff,
          start      = pos_start,
          end        = pos_end,
          type       = "CDS",
          geneID     = gene_id
        )

        # 2) Convert to haplotypes (remove hets & missing)
        hap <- vcf2hap(vcf_filt, hetero_remove = TRUE, na_drop = TRUE)

        # 3) Summarise haplotype table
        hap <- hap_summary(hap)

        # 4) Create output directory & write result
        out_dir <- file.path(res_dir, family, subpop)
        dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

        out_file <- file.path(out_dir, paste0(gene_name, ".hap"))
        write.hap(hap, file = out_file)

        # 5) Free per-gene memory immediately
        rm(vcf_filt, hap)
        gc()

        out_file  # return value = success

      }, error = function(e) {
        message(sprintf("     !! SKIP %s / %s: %s", gene_name, subpop, e$message))
        # Clean up whatever partial objects may exist in this frame
        suppressWarnings({
          if (exists("vcf_filt")) rm(vcf_filt, inherits = TRUE)
          if (exists("hap"))      rm(hap,      inherits = TRUE)
        })
        gc()
        return(NULL)
      })

      if (!is.null(result)) {
        message(sprintf("     [OK] %s", result))
      }

    } # end gene loop

    # Drop the subpopulation VCF before moving to the next one
    rm(vcf)
    gc()
    message(sprintf("  ---- Finished %s ----\n", subpop))

  } # end subpop loop
} # end family loop

message("\n>>> All haplotype analyses completed. Results in: ", res_dir)
