# ============================================================================
# 08_plot_hapNetworks.R
# Batch PDF generation of haplotype networks for all .hap files
# Uses geneHapR::get_hapNet() + plotHapNet()  (base R graphics → pdf/dev.off)
#
# Reads:   results/Haplotype/{Family}/{Subpop}/*.hap
#          raw_data/520_cultivar_info.csv  (AccINFO, groupName = "Subpopulation")
# Writes:  results/Figures/HapNetworks/{Family}/{Subpop}/*_HapNet.pdf
#
# Note:   legend = FALSE is used for batch safety because plotHapNet's legend
#         parameter only accepts absolute coordinates c(x,y) or interactive
#         locator().  Pie chart colours encode subpopulation groups intrinsically.
# ============================================================================

library(geneHapR)

# ---- vcfR compatibility patch (required by geneHapR internals) ----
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
fig_root <- "E:/Claude_Work/results/Figures/HapNetworks"

# ---- Import AccINFO (once, outside loops) ----
# Must use Cultivar.ID as row names so accession IDs (C001, C002...) match .hap files
acc_file <- file.path(raw_dir, "520_cultivar_info.csv")
message(">>> Importing AccINFO from: ", basename(acc_file))
AccINFO <- import_AccINFO(acc_file, sep = ",", na.strings = "NA",
                          row.names = "Cultivar.ID")
message(sprintf(">>> AccINFO: %d samples, cols = %s\n",
                nrow(AccINFO), paste(colnames(AccINFO), collapse = ", ")))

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

  # Output
  out_dir <- file.path(fig_root, family, subpop)
  out_pdf <- file.path(out_dir, paste0(gene_id, "_HapNet.pdf"))

  # ---- Core: import → clean → get_hapNet → plot → save (tryCatch) ----
  result <- tryCatch({

    # 1) Import hapSummary & replace DEL markers
    hapSum <- import_hap(fp)
    hapSum[hapSum == "DEL"] <- "N"

    # 2) Build haplotype network
    hapNet <- get_hapNet(hapSum, AccINFO = AccINFO, groupName = "Subpopulation")

    # 3) Plot & save via base R pdf device
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    pdf(out_pdf, width = 10, height = 8)
    plotHapNet(hapNet,
               scale          = "log2",
               show.mutation  = 2,
               col.link       = 2,
               link.width     = 2,
               main           = gene_id,
               pie.lim        = c(0.5, 2),
               labels         = TRUE,
               cex.legend     = 0.6,
               legend         = FALSE)   # batch-safe: no locator(), no abs coords
    dev.off()

    # 4) Clean memory
    rm(hapSum, hapNet)
    gc()

    out_pdf  # return success marker

  }, error = function(e) {
    message(sprintf("  !! SKIP %s: %s", gene_id, e$message))
    # Ensure graphics device is closed
    if (names(dev.cur()) != "null device") dev.off()
    suppressWarnings({
      if (exists("hapSum")) rm(hapSum, inherits = TRUE)
      if (exists("hapNet")) rm(hapNet, inherits = TRUE)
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
