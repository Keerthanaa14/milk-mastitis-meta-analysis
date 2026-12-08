#!/usr/bin/env Rscript
# Per-study sample-level QC: one multi-page PDF + a summary table.
#   miRNA (--type mirna_counts)       the diagnostics of the lab protocol: library sizes, alignment rate,
#                                     dominance, sparsity, count distribution, TMM logCPM, PCA, t-SNE,
#                                     dendrogram, heatmaps (+ DESeq2 rlog PCA if --deseq2 yes)
#   protein (protein_lfq / _matrix)   identifications per sample, missingness, intensity distributions
#                                     before/after median normalisation, dynamic range and dominance,
#                                     CV within groups, PCA, sample correlation, dendrogram, heatmap
#
# Example:
#   Rscript qc_study.R --study GSE201588 --type mirna_counts --matrix counts.tsv --samples sampleInfo.tsv \
#       --outdir results/qc/GSE201588 --deseq2 yes

suppressPackageStartupMessages({
  library(ggplot2)
  library(pheatmap)
  library(RColorBrewer)
  library(edgeR)
})
script_dir <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(script_dir, "common.R"))

study  <- need("study")
type   <- need("type")
outdir <- need("outdir")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
samples <- read_sample_sheet(need("samples"), opt("group-col", ""))
grp <- factor(samples$group)
cols <- group_colours(grp)
summ <- list()
add <- function(k, v) summ[[k]] <<- as.character(v)
add("study", study)
add("n_samples", nrow(samples))
add("groups", paste(sprintf("%s (n=%d)", levels(grp), as.integer(table(grp))), collapse = "; "))

pdf(file.path(outdir, "sample_qc.pdf"), width = 9, height = 6.5)
safe <- function(label, expr) {
  tryCatch(expr, error = function(e) {
    message(study, ": plot '", label, "' skipped: ", conditionMessage(e))
  })
}
bar_by_sample <- function(vals, ylab, title) {
  d <- data.frame(sample = factor(samples$sample, levels = samples$sample), v = vals, Group = grp)
  ggplot(d, aes(sample, v, fill = Group)) + geom_col() +
    scale_fill_manual(values = cols) +
    labs(title = title, x = NULL, y = ylab) +
    theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
}
box_by_group <- function(vals, ylab, title) {
  d <- data.frame(v = vals, Group = grp)
  ggplot(d, aes(Group, v, fill = Group)) + geom_boxplot(outlier.shape = NA, alpha = 0.7) +
    geom_jitter(width = 0.15, size = 1.8) + scale_fill_manual(values = cols) +
    labs(title = title, x = NULL, y = ylab) + theme_minimal(base_size = 11) + theme(legend.position = "none")
}
sample_boxplot <- function(mat, ylab, title) {
  d <- data.frame(sample = factor(rep(colnames(mat), each = nrow(mat)), levels = colnames(mat)),
                  v = as.vector(mat), Group = rep(grp, each = nrow(mat)))
  d <- d[is.finite(d$v), ]
  ggplot(d, aes(sample, v, fill = Group)) + geom_boxplot(outlier.size = 0.3, linewidth = 0.3) +
    scale_fill_manual(values = cols) + labs(title = title, x = NULL, y = ylab) +
    theme_minimal(base_size = 11) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
}
annot <- data.frame(Group = grp, row.names = samples$sample)
annot_cols <- list(Group = cols)
dendro <- function(mat, title) {
  hc <- hclust(as.dist(1 - cor(mat, use = "pairwise.complete.obs")), method = "complete")
  hc$labels <- paste0(colnames(mat), " (", grp, ")")
  plot(hc, main = title, xlab = "", sub = "", cex = 0.7, hang = -1)
}

# ======================================================================== miRNA
if (type == "mirna_counts") {
  m <- load_mirna_counts(need("matrix"), samples)
  lib <- colSums(m)
  add("n_mirnas", nrow(m))

  # --- library size and alignment rate
  safe("library size", {
    print(bar_by_sample(lib / 1e6, "Million reads (counted)", "Library size by sample"))
    print(box_by_group(lib / 1e6, "Million reads", "Library size by group"))
  })
  add("library_size_CV_pct", sprintf("%.1f", 100 * sd(lib) / mean(lib)))
  acol <- opt("alignment-col", "AlignmentRate")
  if (acol %in% names(samples) && is.numeric(samples[[acol]])) {
    ar <- samples[[acol]]
    safe("alignment rate", {
      print(bar_by_sample(ar, "Proportion mapped", "Alignment rate by sample"))
      print(box_by_group(ar, "Proportion mapped", "Alignment rate by group"))
    })
    add("alignment_rate_CV_pct", sprintf("%.1f", 100 * sd(ar) / mean(ar)))
  }

  # --- expression dominance
  fs <- sort(rowSums(m), decreasing = TRUE)
  top_pct <- sapply(c(5, 10, 20, 50, 100), function(n) 100 * sum(fs[seq_len(min(n, length(fs)))]) / sum(fs))
  names(top_pct) <- paste0("top", c(5, 10, 20, 50, 100), "_pct_of_reads")
  for (k in names(top_pct)) add(k, sprintf("%.2f", top_pct[k]))
  top20 <- data.frame(rank = 1:20, miRNA = names(fs)[1:20], reads = as.numeric(fs[1:20]),
                      pct = 100 * as.numeric(fs[1:20]) / sum(fs))
  top20 <- top20[!is.na(top20$miRNA), ]
  write.table(top20, file.path(outdir, "top20_mirnas.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  safe("dominance", {
    d <- data.frame(rank = seq_along(fs), cum = 100 * cumsum(fs) / sum(fs))
    print(ggplot(d, aes(rank, cum)) + geom_line(colour = "darkred", linewidth = 1) +
            geom_hline(yintercept = c(50, 75, 90), linetype = 2, colour = "grey60") +
            scale_x_log10() + labs(title = "Read concentration", x = "miRNAs ranked by abundance (log10)",
                                   y = "Cumulative % of reads") + theme_minimal(base_size = 11))
    top20$miRNA <- factor(top20$miRNA, levels = rev(top20$miRNA))
    print(ggplot(top20, aes(miRNA, pct)) + geom_col(fill = "steelblue") + coord_flip() +
            labs(title = "Top 20 miRNAs by share of reads", x = NULL, y = "% of all reads") + theme_minimal(base_size = 11))
  })

  # --- sparsity
  zero_feat <- 100 * rowMeans(m == 0)
  zero_samp <- 100 * colMeans(m == 0)
  add("mean_zero_pct_per_mirna", sprintf("%.1f", mean(zero_feat)))
  add("highly_sparse_mirnas_gt70pct_zero", sum(zero_feat > 70))
  safe("sparsity", {
    cat_df <- data.frame(category = factor(c(">70% zeros", "30-70%", "<=30%"), levels = c(">70% zeros", "30-70%", "<=30%")),
                         n = c(sum(zero_feat > 70), sum(zero_feat > 30 & zero_feat <= 70), sum(zero_feat <= 30)))
    print(ggplot(cat_df, aes(category, n, fill = category)) + geom_col() +
            scale_fill_manual(values = c("#d62728", "#ff7f0e", "#2ca02c")) +
            labs(title = "Sparsity of miRNAs across samples", x = NULL, y = "Number of miRNAs") +
            theme_minimal(base_size = 11) + theme(legend.position = "none"))
    print(bar_by_sample(zero_samp, "% of miRNAs with zero counts", "Zeros per sample"))
  })

  # --- raw count distribution
  safe("count distribution", {
    print(ggplot(data.frame(x = log2(rowSums(m) + 1)), aes(x)) + geom_histogram(bins = 50, fill = "steelblue") +
            labs(title = "Distribution of total counts per miRNA", x = "log2(total reads + 1)", y = "miRNAs") +
            theme_minimal(base_size = 11))
    print(sample_boxplot(log2(m + 1), "log2(count + 1)", "Raw counts by sample"))
  })

  # --- filter + TMM, as in the DE step
  y <- DGEList(counts = m, group = grp)
  keep <- filterByExpr(y, group = grp, min.count = 10, min.total.count = 15)
  add("mirnas_after_filter", sum(keep))
  if (sum(keep) >= 3) {
    yk <- y[keep, , keep.lib.sizes = FALSE]
    yk <- calcNormFactors(yk, method = "TMM")
    nf <- yk$samples$norm.factors
    add("tmm_factor_range", sprintf("%.2f-%.2f", min(nf), max(nf)))
    add("tmm_extreme_samples", paste(samples$sample[abs(nf - 1) > 0.5], collapse = ","))
    lcpm <- cpm(yk, log = TRUE, prior.count = 2)
    colnames(lcpm) <- samples$sample

    safe("tmm factors", print(bar_by_sample(nf, "TMM factor", "TMM normalisation factors")))
    safe("logcpm box", print(sample_boxplot(lcpm, "log2 CPM (TMM)", "Normalised expression by sample")))

    pc <- pca_plot(lcpm, grp, "PCA - edgeR TMM logCPM")
    if (!is.null(pc)) { print(pc$plot); print(pc$scree); add("PC1_PC2_variance_pct", sprintf("%.1f, %.1f", pc$var[1], pc$var[2])) }

    safe("dendrogram", { par(mar = c(4, 4, 3, 1)); dendro(lcpm, "Hierarchical clustering (1 - Pearson, logCPM)") })

    safe("correlation heatmap", {
      cm <- cor(lcpm)
      pheatmap(cm, annotation_col = annot, annotation_row = annot, annotation_colors = annot_cols,
               color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100), main = "Sample correlation (logCPM)",
               fontsize = 8)
    })
    safe("top variable heatmap", {
      v <- apply(lcpm, 1, var)
      top <- names(sort(v, decreasing = TRUE))[seq_len(min(50, length(v)))]
      pheatmap(t(scale(t(lcpm[top, , drop = FALSE]))), annotation_col = annot, annotation_colors = annot_cols,
               color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100), fontsize_row = 6, fontsize_col = 7,
               main = "Top 50 most variable miRNAs (row z-score)")
    })
    safe("tsne", {
      if (!requireNamespace("Rtsne", quietly = TRUE)) stop("Rtsne not installed")
      n <- ncol(lcpm)
      perp <- min(5, (n - 1) / 3 - 0.01)
      if (perp < 1) stop("too few samples for t-SNE")
      set.seed(42)
      ts <- Rtsne::Rtsne(t(lcpm), perplexity = perp, check_duplicates = FALSE)
      d <- data.frame(Dim1 = ts$Y[, 1], Dim2 = ts$Y[, 2], Group = grp, Sample = colnames(lcpm))
      print(ggplot(d, aes(Dim1, Dim2, colour = Group, label = Sample)) + geom_point(size = 3.5, alpha = 0.85) +
              geom_text(vjust = -0.9, size = 2.6, check_overlap = TRUE, show.legend = FALSE) +
              scale_colour_manual(values = cols) + labs(title = "t-SNE (logCPM)") + theme_minimal(base_size = 11))
    })
    if (identical(opt("deseq2", "no"), "yes")) {
      safe("deseq2 rlog PCA", {
        if (!requireNamespace("DESeq2", quietly = TRUE)) stop("DESeq2 not installed")
        cd <- data.frame(grp = grp, row.names = samples$sample)
        dds <- DESeq2::DESeqDataSetFromMatrix(m[keep, , drop = FALSE], cd, ~ grp)
        tr <- if (ncol(m) > 60) DESeq2::vst(dds, blind = FALSE) else DESeq2::rlog(dds, blind = FALSE)
        pc2 <- pca_plot(SummarizedExperiment::assay(tr), grp, paste("PCA - DESeq2", if (ncol(m) > 60) "vst" else "rlog"))
        if (!is.null(pc2)) print(pc2$plot)
      })
    }
  } else {
    message(study, ": fewer than 3 miRNAs pass the filter; normalised plots skipped")
  }

  # ======================================================================== protein
} else if (grepl("^protein", type)) {
  pr <- load_protein(type, need("matrix"), samples)
  x <- pr$m                           # linear intensities, NA = missing
  gene <- pr$gene
  lab <- ifelse(nzchar(gene), gene, rownames(x))
  lx <- log2(x)
  add("n_proteins_after_filters", nrow(x))
  if (type == "protein_lfq")
    add("removed_reverse_contaminant_site", paste(pr$n_removed, collapse = " / "))

  # --- identifications per sample and missingness
  n_id <- colSums(!is.na(x))
  miss_pct <- 100 * colMeans(is.na(x))
  add("median_proteins_per_sample", median(n_id))
  add("median_missing_pct_per_sample", sprintf("%.1f", median(miss_pct)))
  safe("identifications", {
    print(bar_by_sample(n_id, "Proteins quantified", "Proteins quantified per sample"))
    print(box_by_group(n_id, "Proteins quantified", "Proteins quantified by group"))
    print(bar_by_sample(miss_pct, "% missing", "Missing values per sample"))
  })
  safe("detection rate", {
    det <- rowMeans(!is.na(x))
    print(ggplot(data.frame(det = 100 * det), aes(det)) + geom_histogram(bins = 20, fill = "steelblue") +
            labs(title = "Detection rate per protein", x = "% of samples with a value", y = "Proteins") +
            theme_minimal(base_size = 11))
    add("proteins_in_all_samples", sum(det == 1))
    add("proteins_in_lt50pct_samples", sum(det < 0.5))
  })
  safe("missingness map", {
    ms <- 1 * is.na(x)
    ord <- order(rowSums(ms))
    ms <- ms[ord[seq(1, length(ord), length.out = min(600, length(ord)))], , drop = FALSE]
    pheatmap(ms, cluster_rows = FALSE, cluster_cols = TRUE, show_rownames = FALSE, annotation_col = annot,
             annotation_colors = annot_cols, color = c("white", "firebrick"), legend = FALSE, fontsize_col = 7,
             main = "Missingness map (red = missing; proteins ordered by missing count)")
  })

  # --- intensity distributions before / after median normalisation
  med <- apply(lx, 2, median, na.rm = TRUE)
  lxn <- sweep(lx, 2, med - mean(med), "-")
  add("sample_median_log2_range", sprintf("%.2f-%.2f", min(med), max(med)))
  safe("intensity boxplots", {
    print(sample_boxplot(lx, "log2 intensity", "Intensities before normalisation"))
    print(sample_boxplot(lxn, "log2 intensity", "Intensities after median normalisation"))
  })
  safe("intensity density", {
    d <- data.frame(v = as.vector(lxn), sample = rep(colnames(lxn), each = nrow(lxn)), Group = rep(grp, each = nrow(lxn)))
    d <- d[is.finite(d$v), ]
    print(ggplot(d, aes(v, group = sample, colour = Group)) + geom_density(linewidth = 0.5) +
            scale_colour_manual(values = cols) + labs(title = "Intensity density per sample (normalised)", x = "log2 intensity") +
            theme_minimal(base_size = 11))
  })

  # --- dynamic range and dominance
  safe("dynamic range", {
    mu <- rowMeans(lxn, na.rm = TRUE)
    o <- order(mu, decreasing = TRUE)
    d <- data.frame(rank = seq_along(o), mu = mu[o], lab = lab[o])
    lin <- 2^mu
    top_share <- sapply(c(5, 10, 20), function(n) 100 * sum(sort(lin, decreasing = TRUE)[1:min(n, length(lin))]) / sum(lin))
    for (i in 1:3) add(paste0("top", c(5, 10, 20)[i], "_pct_of_intensity"), sprintf("%.1f", top_share[i]))
    print(ggplot(d, aes(rank, mu)) + geom_point(size = 0.8, alpha = 0.6) +
            geom_text(data = head(d, 10), aes(label = lab), hjust = -0.1, size = 2.8, colour = "darkred") +
            labs(title = "Dynamic range (mean log2 intensity by rank)",
                 subtitle = sprintf("Top 10 proteins carry %.0f%% of summed intensity", top_share[2]),
                 x = "Protein rank", y = "Mean log2 intensity") + theme_minimal(base_size = 11))
    write.table(data.frame(protein = rownames(lxn)[o][1:20], gene = lab[o][1:20], mean_log2 = mu[o][1:20]),
                file.path(outdir, "top20_proteins.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  })

  # --- CV within groups (raw intensities)
  safe("CV", {
    cv <- do.call(rbind, lapply(levels(grp), function(g) {
      xi <- x[, grp == g, drop = FALSE]
      ok <- rowSums(!is.na(xi)) >= 3
      if (!any(ok)) return(NULL)
      v <- 100 * apply(xi[ok, , drop = FALSE], 1, function(r) sd(r, na.rm = TRUE) / mean(r, na.rm = TRUE))
      data.frame(Group = g, CV = v)
    }))
    if (is.null(cv)) stop("no group has >= 3 valid values")
    med_cv <- tapply(cv$CV, cv$Group, median)
    add("median_CV_pct_by_group", paste(sprintf("%s=%.1f", names(med_cv), med_cv), collapse = "; "))
    print(ggplot(cv, aes(CV, colour = Group)) + geom_density(linewidth = 0.8) +
            scale_colour_manual(values = cols) + coord_cartesian(xlim = c(0, 150)) +
            labs(title = "Within-group CV of protein intensities", x = "CV (%)",
                 subtitle = paste("Median CV:", paste(sprintf("%s %.0f%%", names(med_cv), med_cv), collapse = ", "))) +
            theme_minimal(base_size = 11))
  })

  # --- multivariate views (proteins seen in >= 70% of samples; gaps filled for display only)
  valid <- rowMeans(!is.na(lxn)) >= 0.7
  add("proteins_used_for_pca_seen_in_70pct", sum(valid))
  if (sum(valid) >= 10) {
    xm <- lxn[valid, , drop = FALSE]
    for (i in seq_len(nrow(xm))) { na <- is.na(xm[i, ]); if (any(na)) xm[i, na] <- min(xm[i, ], na.rm = TRUE) - 1 }
    pc <- pca_plot(xm, grp, "PCA - normalised log2 intensities (gaps filled for display)")
    if (!is.null(pc)) { print(pc$plot); print(pc$scree); add("PC1_PC2_variance_pct", sprintf("%.1f, %.1f", pc$var[1], pc$var[2])) }
    safe("dendrogram", { par(mar = c(4, 4, 3, 1)); dendro(xm, "Hierarchical clustering (1 - Pearson)") })
    safe("correlation heatmap", {
      pheatmap(cor(xm), annotation_col = annot, annotation_row = annot, annotation_colors = annot_cols,
               color = colorRampPalette(rev(brewer.pal(9, "Blues")))(100), main = "Sample correlation", fontsize = 8)
    })
    safe("top variable heatmap", {
      v <- apply(xm, 1, var)
      top <- names(sort(v, decreasing = TRUE))[seq_len(min(50, length(v)))]
      mat <- t(scale(t(xm[top, , drop = FALSE])))
      rownames(mat) <- lab[match(top, rownames(lxn))]
      pheatmap(mat, annotation_col = annot, annotation_colors = annot_cols,
               color = colorRampPalette(rev(brewer.pal(9, "RdBu")))(100), fontsize_row = 6, fontsize_col = 7,
               main = "Top 50 most variable proteins (row z-score)")
    })
  } else {
    message(study, ": fewer than 10 proteins seen in >= 70% of samples; multivariate plots skipped")
  }
} else {
  stop("qc_study.R: unsupported --type ", type)
}

while (dev.cur() > 1) dev.off()
write.table(data.frame(metric = names(summ), value = unlist(summ)),
            file.path(outdir, "sample_qc_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message(study, ": QC written to ", outdir)
