# ============================================================================
# 07_plot_geneModels.R
# Visualise haplotype variant positions on gene structure models (PDF)
# Uses geneHapR::displayVarOnGeneModel() — base R graphics → pdf()/dev.off()
#
# Reads:   results/Haplotype/{Family}/{Subpop}/*.hap
#          raw_data/osa1_r7.all_models.gff3.gz
#          raw_data/{PME,PMEI}_info.csv  (for gene coordinates)
# Writes:  results/Figures/GeneModels/{Family}/{Subpop}/*_GeneModel.pdf
# ============================================================================

library(geneHapR)

# ---- vcfR compatibility patch (needed by geneHapR internals) ----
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
message(">>> geneHapR patched for vcfR >= 1.15\n")

# ---- Paths ----
raw_dir  <- "E:/Claude_Work/raw_data"
hap_root <- "E:/Claude_Work/results/Haplotype"
fig_root <- "E:/Claude_Work/results/Figures/GeneModels"

# ---- Load GFF (once, outside all loops) ----
gff_file <- file.path(raw_dir, "osa1_r7.all_models.gff3.gz")
message(">>> Loading GFF: ", basename(gff_file))
gff <- import_gff(gff_file)
gff$Name[is.na(gff$Name)] <- ""
message(">>> GFF loaded.\n")

# ---- Build gene coordinate lookup from both info CSVs ----
# Columns: GeneName, Chr, Start, End, LocusID (no header)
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
message(sprintf(">>> Gene coordinate DB: %d entries\n", nrow(gene_db)))

# ---- Discover all .hap files ----
hap_files <- list.files(hap_root, pattern = "\\.hap$",
                        recursive = TRUE, full.names = TRUE)
message(sprintf(">>> Found %d .hap files to process\n", length(hap_files)))

# ---- Counters ----
n_ok   <- 0L
n_skip <- 0L

# ---- Loop over each .hap file ----
for (fp in hap_files) {

  # Parse path components
  gene_id <- sub("\\.hap$", "", basename(fp))
  subpop  <- basename(dirname(fp))
  family  <- basename(dirname(dirname(fp)))

  # Look up gene coordinates
  gidx <- which(gene_db$GeneName == gene_id)
  if (length(gidx) == 0) {
    message(sprintf("  !! SKIP %s: gene not found in coordinate DB", gene_id))
    n_skip <- n_skip + 1L
    next
  }
  chr_gff   <- gene_db$ChrGFF[gidx[1]]
  pos_start <- gene_db$Start[gidx[1]] - 100
  pos_end   <- gene_db$End[gidx[1]]   + 100

  # Output
  out_dir <- file.path(fig_root, family, subpop)
  out_pdf <- file.path(out_dir, paste0(gene_id, "_GeneModel.pdf"))

  # ---- Core: import → plot → save (tryCatch) ----
  result <- tryCatch({

    # Import
    hapSum <- import_hap(fp)

    # Plot & save via base R pdf device
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    pdf(out_pdf, width = 8, height = 4)
    displayVarOnGeneModel(
      hapSummary  = hapSum,
      gff         = gff,
      Chr         = chr_gff,
      startPOS    = pos_start,
      endPOS      = pos_end,
      cex         = 0.8,
      CDS_h       = 0.05,
      fiveUTR_h   = 0.25,
      threeUTR_h  = 0.25
    )
    dev.off()

    # Clean
    rm(hapSum)
    gc()

    out_pdf

  }, error = function(e) {
    message(sprintf("  !! SKIP %s: %s", gene_id, e$message))
    # Ensure device is off even on error
    if (names(dev.cur()) != "null device") dev.off()
    suppressWarnings({
      if (exists("hapSum")) rm(hapSum, inherits = TRUE)
    })
    gc()
    return(NULL)
  })

  if (!is.null(result)) {
    n_ok <- n_ok + 1L
  } else {
    n_skip <- n_skip + 1L
  }

} # end file loop

# ---- Final report ----
message(sprintf("\n>>> Done.  PDFs generated: %d  |  Skipped: %d  |  Total: %d",
                n_ok, n_skip, length(hap_files)))
message("    Figures saved under: ", fig_root)
