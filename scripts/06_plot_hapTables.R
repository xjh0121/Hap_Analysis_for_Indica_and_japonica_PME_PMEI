# ============================================================================
# 06_plot_hapTables.R
# Batch PDF generation of haplotype tables for all .hap files
# Uses geneHapR::plotHapTable() + ggplot2::ggsave()
#
# Reads from:  results/Haplotype/{Family}/{Subpop}/*.hap
# Writes to:   results/Figures/HapTables/{Family}/{Subpop}/*_HapTable.pdf
# ============================================================================

library(geneHapR)
library(ggplot2)

# ---- Paths ----
hap_root <- "E:/Claude_Work/results/Haplotype"
fig_root <- "E:/Claude_Work/results/Figures/HapTables"

# ---- Discover all .hap files ----
hap_files <- list.files(hap_root, pattern = "\\.hap$",
                        recursive = TRUE, full.names = TRUE)
message(sprintf(">>> Found %d .hap files to process\n", length(hap_files)))

# ---- Counters ----
n_ok  <- 0L
n_skip <- 0L

# ---- Loop over each .hap file ----
for (fp in hap_files) {

  # Parse path components: Haplotype/{Family}/{Subpop}/{Gene}.hap
  gene_id   <- sub("\\.hap$", "", basename(fp))                # e.g. "OsPME1"
  subpop    <- basename(dirname(fp))                            # e.g. "Japonica"
  family    <- basename(dirname(dirname(fp)))                   # e.g. "PME"

  # Output directory & file
  out_dir <- file.path(fig_root, family, subpop)
  out_pdf <- file.path(out_dir, paste0(gene_id, "_HapTable.pdf"))

  # ---- Core plotting in tryCatch ----
  result <- tryCatch({

    # 1) Import
    hap <- import_hap(fp)

    # 2) Plot — suppress the aes_() deprecation noise from geneHapR
    suppressWarnings({
      p <- plotHapTable(hap,
                        hapPrefix        = "H",
                        angle            = 45,
                        displayIndelSize = 0,
                        title            = gene_id)
    })

    # 3) Save
    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
    ggsave(out_pdf, plot = p, width = 8, height = 6, device = "pdf")

    # 4) Clean
    rm(hap, p)
    gc()

    out_pdf  # return as success marker

  }, error = function(e) {
    message(sprintf("  !! SKIP %s: %s", gene_id, e$message))
    suppressWarnings({
      if (exists("hap")) rm(hap, inherits = TRUE)
      if (exists("p"))   rm(p,   inherits = TRUE)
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
