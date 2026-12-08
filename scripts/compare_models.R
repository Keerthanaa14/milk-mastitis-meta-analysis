#!/usr/bin/env Rscript
# Side-by-side comparison of the random-effects (REML, z test) and Hartung-Knapp results of one meta-analysis table.
#   Rscript compare_models.R --meta results/meta/mirna__mastitis_vs_healthy.edger.tsv --label mirna__mastitis_vs_healthy.edger \
#       --out-tsv results/meta_compare/x.tsv --out-pdf results/meta_compare/x.pdf [--fdr 0.05]
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(key, default = NULL) { i <- which(args == paste0("--", key)); if (!length(i)) default else args[i[1] + 1] }
meta <- opt("meta"); label <- opt("label", basename(meta)); fdr <- as.numeric(opt("fdr", "0.05"))
out_tsv <- opt("out-tsv"); out_pdf <- opt("out-pdf")
if (is.null(meta) || is.null(out_tsv) || is.null(out_pdf)) stop("need --meta, --out-tsv and --out-pdf")
x <- read.delim(meta, stringsAsFactors = FALSE)
if (!all(c("p_RE", "p_HK") %in% names(x))) stop("meta table lacks p_RE / p_HK")
if (!"fdr_RE" %in% names(x)) x$fdr_RE <- p.adjust(x$p_RE, "BH")
if (!"fdr_HK" %in% names(x)) x$fdr_HK <- p.adjust(x$p_HK, "BH")
sig_re <- !is.na(x$fdr_RE) & x$fdr_RE < fdr
sig_hk <- !is.na(x$fdr_HK) & x$fdr_HK < fdr
x$call <- ifelse(sig_re & sig_hk, "both", ifelse(sig_re, "RE only", ifelse(sig_hk, "HK only", "neither")))
keep <- intersect(c("feature", "n_studies", "log2FC_RE", "p_RE", "fdr_RE", "p_HK", "fdr_HK", "call", "tau2", "I2",
                    "direction_consistent", "loo_robust", "studies"), names(x))
tab <- x[order(factor(x$call, c("both", "RE only", "HK only", "neither")), x$p_HK, x$p_RE), keep]
dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
write.table(tab, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

cols <- c(both = "darkgreen", `RE only` = "coral", `HK only` = "steelblue", neither = "grey75")
x$lre <- -log10(pmax(x$p_RE, 1e-300)); x$lhk <- -log10(pmax(x$p_HK, 1e-300))
cnt <- table(factor(x$call, names(cols)))
sub <- sprintf("%d features; FDR < %.2f: RE %d, HK %d, both %d", nrow(x), fdr, sum(sig_re), sum(sig_hk), sum(sig_re & sig_hk))
pdf(out_pdf, width = 8, height = 6)
print(ggplot(x[!is.na(x$lhk), ], aes(lre, lhk, colour = call)) + geom_point(alpha = 0.6, size = 1.6) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) + scale_colour_manual(values = cols) +
  labs(title = paste("RE vs Hartung-Knapp -", label), subtitle = sub, x = "-log10 p (RE, z test)", y = "-log10 p (HK)", colour = NULL) +
  theme_minimal(base_size = 11))
print(ggplot(data.frame(call = names(cnt), n = as.integer(cnt)), aes(call, n, fill = call)) + geom_col() +
  geom_text(aes(label = n), vjust = -0.4) + scale_fill_manual(values = cols) +
  labs(title = paste("Features significant under each model -", label), subtitle = sub, x = NULL, y = "Features") +
  theme_minimal(base_size = 11) + theme(legend.position = "none"))
dev.off()
message(label, ": ", sub, " -> ", out_tsv)
