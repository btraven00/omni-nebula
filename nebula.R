#!/usr/bin/env Rscript
# NEBULA (He et al. 2021): negative binomial gamma mixed model per gene, donor as random effect
# (model NBGMM, method LN), treated against control.
#
#   Rscript nebula.R --data_h5ad D.h5ad --output_dir O --name N [--threads 8]
#
# Contract: README.md.
# ponytail: NEBULA is on CRAN, not on conda; installed at a fixed version on first use. A conda
# package or an image removes the network access at run time.
# Under flock: a plan starts several fits at once, and they share the env's library.
if (!requireNamespace("nebula", quietly = TRUE))
    system2("flock", c(file.path(.libPaths()[1], ".omni-install.lock"), file.path(R.home("bin"), "Rscript"), "-e", shQuote(
        'if (!requireNamespace("nebula", quietly = TRUE)) remotes::install_version("nebula", "1.5.9", upgrade = "never", repos = "https://cloud.r-project.org")')))

suppressPackageStartupMessages({library(Matrix); library(rhdf5)})

arg <- function(flag, default = NULL) {
    a <- commandArgs(trailingOnly = TRUE); i <- match(flag, a)
    if (is.na(i)) { if (is.null(default)) stop("missing ", flag); default } else a[i + 1]
}
threads <- as.integer(arg("--threads", "8"))
name <- arg("--name"); out <- arg("--output_dir")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# the h5ad, without anndata: X is CSR cells x genes, which is CSC genes x cells
f <- arg("--data_h5ad")
column <- function(path) {  # a string column of obs: plain, or anndata's categorical (codes + categories)
    v <- h5read(f, path)
    if (is.list(v)) as.character(v$categories)[v$codes + 1] else as.character(v)
}
genes <- as.character(h5read(f, "var/_index"))
donor <- column("obs/donor")
treatment <- as.numeric(h5read(f, "obs/treatment"))
x <- h5read(f, "X")
counts <- new("dgCMatrix", i = as.integer(x$indices), p = as.integer(x$indptr), x = as.numeric(x$data),
              Dim = c(length(genes), length(donor)), Dimnames = list(genes, NULL))
stopifnot(length(treatment) == ncol(counts), all(counts@x == round(counts@x)))

# each donor's cells contiguous, as the package requires
o <- order(donor); counts <- counts[, o]; donor <- donor[o]; treatment <- treatment[o]
total <- colSums(counts)
design <- cbind(intercept = 1, treatment = treatment)

t0 <- proc.time()[["elapsed"]]
r <- nebula::nebula(counts, donor, pred = design, offset = total, model = "NBGMM", method = "LN", ncore = threads, verbose = FALSE)
s <- r$summary[match(genes, r$summary$gene), ]  # NEBULA drops genes it filters out: NA rows here
res <- data.frame(gene_id = genes, log2fc = s$logFC_treatment / log(2), pvalue = s$p_treatment,
                  converged = !is.na(s$p_treatment) & r$convergence[match(genes, r$summary$gene)] > -20)  # 1 and -10: converged; -20 or lower: possible failure
seconds <- proc.time()[["elapsed"]] - t0
res$log2fc[!is.finite(res$log2fc)] <- NA

write.table(res, file.path(out, paste0(name, "_de.tsv")), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
writeLines(jsonlite::toJSON(list(method = "nebula", threads = threads, fit_seconds = seconds,
                                 cells = ncol(counts), genes = nrow(counts), donors = length(unique(donor)),
                                 version = as.character(packageVersion("nebula")), r = R.version.string),
                            auto_unbox = TRUE, digits = 6), file.path(out, paste0(name, "_de.json")))
cat(sprintf("nebula: %d genes, %d not converged, %d NA, %.1f s\n", nrow(res),
            sum(!res$converged), sum(is.na(res$pvalue)), seconds))
