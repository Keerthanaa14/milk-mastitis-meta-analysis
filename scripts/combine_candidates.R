#!/usr/bin/env Rscript
# Stack the per-class candidate tables of one contrast into one file (sorted by tier, then FDR).
#   Rscript combine_candidates.R --files a.tsv,b.tsv --out all.tsv
args <- commandArgs(trailingOnly = TRUE)
opt <- function(key) { i <- which(args == paste0("--", key)); if (!length(i)) stop("missing --", key); args[i[1] + 1] }
files <- strsplit(opt("files"), ",")[[1]]; out <- opt("out")
tabs <- lapply(files, function(f) if (file.size(f) > 1) read.delim(f, stringsAsFactors = FALSE, check.names = FALSE) else NULL)
tabs <- Filter(function(t) !is.null(t) && nrow(t) > 0, tabs)
res <- if (length(tabs)) do.call(rbind, tabs) else data.frame()
if (nrow(res)) res <- res[order(res$tier, res$fdr), ]
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
message("wrote ", nrow(res), " candidates -> ", out)
