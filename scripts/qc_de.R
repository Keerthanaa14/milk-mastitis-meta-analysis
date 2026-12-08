#!/usr/bin/env Rscript
# Per study + contrast: plots from the standardised DE tables (one PDF).
#   every method: volcano, p-value histogram, top-20 bar plot
#   two methods (edgeR + DESeq2): log2FC scatter, -log10 p scatter, Bland-Altman, agreement table/bar
#
# Example:
#   Rscript qc_de.R --files de/a.edger.tsv,de/a.deseq2.tsv --methods edger,deseq2 --label a__sub_vs_healthy \
#       --out results/qc/a__sub_vs_healthy/de_qc.pdf

suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
opt <- function(key) { i <- which(args == paste0("--", key)); if (!length(i)) stop("missing --", key); args[i[1] + 1] }
files <- strsplit(opt("files"), ",")[[1]]
methods <- strsplit(opt("methods"), ",")[[1]]
label <- opt("label")
out <- opt("out")
fdr_thr <- 0.05
lfc_thr <- 1
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)

tabs <- lapply(files, function(f) {
  x <- read.delim(f, stringsAsFactors = FALSE)
  x$name <- ifelse(!is.na(x$gene_symbol) & nzchar(x$gene_symbol), x$gene_symbol, x$feature_id)
  x$sig <- !is.na(x$padj) & x$padj < fdr_thr
  x$dir <- ifelse(x$sig & x$log2FC > 0, "up", ifelse(x$sig & x$log2FC < 0, "down", "ns"))
  x
})
names(tabs) <- methods
dir_cols <- c(up = "#d62728", down = "#1f77b4", ns = "grey70")

pdf(out, width = 9, height = 6.5)
for (mth in methods) {
  x <- tabs[[mth]]
  n_sig <- sum(x$sig)
  n_up <- sum(x$dir == "up"); n_dn <- sum(x$dir == "down")
  sub <- sprintf("%s: %d features tested, %d significant at FDR < %.2f (%d up, %d down)", mth, nrow(x), n_sig, fdr_thr, n_up, n_dn)

  x$nlp <- -log10(pmax(x$pvalue, 1e-300))
  sx <- x[x$sig & !is.na(x$nlp), ]
  lab_df <- head(sx[order(sx$pvalue), ], 10)
  print(ggplot(x[!is.na(x$nlp), ], aes(log2FC, nlp, colour = dir)) +
          geom_point(alpha = 0.6, size = 1.6) +
          geom_vline(xintercept = c(-lfc_thr, lfc_thr), linetype = 2, colour = "grey60") +
          geom_text(data = lab_df, aes(label = name), size = 2.6, vjust = -0.7, check_overlap = TRUE, show.legend = FALSE) +
          scale_colour_manual(values = dir_cols, breaks = c("up", "down", "ns")) +
          labs(title = paste("Volcano -", label), subtitle = sub, x = "log2 fold change", y = "-log10 p", colour = NULL) +
          theme_minimal(base_size = 11))

  print(ggplot(x[!is.na(x$pvalue), ], aes(pvalue)) + geom_histogram(breaks = seq(0, 1, 0.05), fill = "steelblue", colour = "white") +
          labs(title = paste("P-value histogram -", mth, "-", label),
               subtitle = "Flat = little signal; spike near 0 = signal; U-shape or spike near 1 = check the model",
               x = "p-value", y = "Features") + theme_minimal(base_size = 11))

  top <- head(x[order(x$padj, x$pvalue), ], 20)
  top <- top[order(top$log2FC), ]
  top$name <- factor(top$name, levels = top$name)
  print(ggplot(top, aes(name, log2FC, fill = dir)) + geom_col() + coord_flip() +
          scale_fill_manual(values = dir_cols) +
          labs(title = paste("Top 20 by FDR -", mth, "-", label), subtitle = sub, x = NULL, y = "log2 fold change", fill = NULL) +
          theme_minimal(base_size = 10))
}

if (length(methods) == 2) {
  a <- tabs[[1]]; b <- tabs[[2]]
  m <- merge(a[, c("feature_id", "name", "log2FC", "pvalue", "padj", "sig")],
             b[, c("feature_id", "log2FC", "pvalue", "padj", "sig")], by = "feature_id", suffixes = c(".a", ".b"))
  ma <- methods[1]; mb <- methods[2]
  r_fc <- cor(m$log2FC.a, m$log2FC.b, use = "complete.obs")
  rs_fc <- cor(m$log2FC.a, m$log2FC.b, method = "spearman", use = "complete.obs")
  m$p.a <- -log10(pmax(m$pvalue.a, 1e-300)); m$p.b <- -log10(pmax(m$pvalue.b, 1e-300))
  r_p <- cor(m$p.a, m$p.b, use = "complete.obs")
  m$cat <- ifelse(m$sig.a & m$sig.b, "both", ifelse(m$sig.a, paste("only", ma), ifelse(m$sig.b, paste("only", mb), "neither")))
  cat_cols <- setNames(c("darkgreen", "steelblue", "coral", "grey75"), c("both", paste("only", ma), paste("only", mb), "neither"))

  print(ggplot(m, aes(log2FC.a, log2FC.b, colour = cat)) + geom_point(alpha = 0.6, size = 1.6) +
          geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "red") +
          scale_colour_manual(values = cat_cols) +
          labs(title = paste("log2FC:", ma, "vs", mb, "-", label), subtitle = sprintf("Pearson r = %.3f, Spearman = %.3f", r_fc, rs_fc),
               x = paste(ma, "log2FC"), y = paste(mb, "log2FC"), colour = NULL) + theme_minimal(base_size = 11))

  print(ggplot(m, aes(p.a, p.b, colour = cat)) + geom_point(alpha = 0.6, size = 1.6) +
          geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "red") +
          scale_colour_manual(values = cat_cols) +
          labs(title = paste("-log10 p:", ma, "vs", mb, "-", label), subtitle = sprintf("Pearson r = %.3f", r_p),
               x = paste(ma, "-log10 p"), y = paste(mb, "-log10 p"), colour = NULL) + theme_minimal(base_size = 11))

  m$mean_fc <- (m$log2FC.a + m$log2FC.b) / 2
  m$diff_fc <- m$log2FC.a - m$log2FC.b
  md <- mean(m$diff_fc, na.rm = TRUE); sdd <- sd(m$diff_fc, na.rm = TRUE)
  print(ggplot(m, aes(mean_fc, diff_fc)) + geom_point(alpha = 0.5, size = 1.4) +
          geom_hline(yintercept = md, colour = "red") +
          geom_hline(yintercept = md + c(-1.96, 1.96) * sdd, linetype = 2, colour = "blue") +
          labs(title = paste("Bland-Altman of log2FC -", label),
               subtitle = sprintf("mean difference %.3f, limits %.3f to %.3f", md, md - 1.96 * sdd, md + 1.96 * sdd),
               x = "mean log2FC", y = paste(ma, "-", mb)) + theme_minimal(base_size = 11))

  tb <- as.data.frame(table(factor(m$cat, levels = names(cat_cols))), stringsAsFactors = FALSE)
  names(tb) <- c("category", "n")
  print(ggplot(tb, aes(category, n, fill = category)) + geom_col() + geom_text(aes(label = n), vjust = -0.4) +
          scale_fill_manual(values = cat_cols) +
          labs(title = paste("Agreement at FDR <", fdr_thr, "-", label), x = NULL, y = "Features") +
          theme_minimal(base_size = 11) + theme(legend.position = "none"))

  agree <- data.frame(label = label, n_features = nrow(m), logFC_pearson = r_fc, logFC_spearman = rs_fc, p_pearson = r_p,
                      n_sig_a = sum(m$sig.a), n_sig_b = sum(m$sig.b), n_both = sum(m$sig.a & m$sig.b),
                      n_both_same_direction = sum(m$sig.a & m$sig.b & sign(m$log2FC.a) == sign(m$log2FC.b)))
  names(agree)[6:7] <- paste0("n_sig_", c(ma, mb))
  write.table(agree, sub("\\.pdf$", "_method_agreement.tsv", out), sep = "\t", quote = FALSE, row.names = FALSE)
}
dev.off()
message(label, ": DE QC written to ", out)
