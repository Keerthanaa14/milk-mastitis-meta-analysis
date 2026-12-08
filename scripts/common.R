# Shared helpers for the QC scripts (qc_study.R). de_study.R keeps its own copy of this loading
# logic; if you change how samples or matrices are read, change it in both places.

args <- commandArgs(trailingOnly = TRUE)
opt <- function(key, default = NULL) {
  i <- which(args == paste0("--", key))
  if (length(i) == 0) return(default)
  args[i[1] + 1]
}
need <- function(key) {
  v <- opt(key)
  if (is.null(v) || !nzchar(v)) stop("missing required argument --", key)
  v
}

# sample sheet: sample (or sampleID) + a group column (condition > DEgroup > Group > group)
read_sample_sheet <- function(path, group_col = "") {
  samples <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  names(samples)[tolower(names(samples)) %in% c("sampleid", "sample_id")] <- "sample"
  cands <- c("condition", "DEgroup", "Group", "group")
  if (!nzchar(group_col)) group_col <- cands[cands %in% names(samples)][1]
  if (is.na(group_col) || !group_col %in% names(samples))
    stop("no group column found (tried ", paste(cands, collapse = ", "), ")")
  samples$group <- trimws(as.character(samples[[group_col]]))
  if (!"sample" %in% names(samples)) stop("sample sheet needs a sample (or sampleID) column")
  samples
}

# raw miRNA count matrix (features x samples), columns matched to the sample sheet
load_mirna_counts <- function(path, samples) {
  m <- read.delim(path, row.names = 1, check.names = FALSE)
  if (!all(samples$sample %in% colnames(m))) {
    cn <- gsub("\\.", "-", sub("^X", "", colnames(m)))
    if (all(samples$sample %in% cn)) colnames(m) <- cn
  }
  miss <- setdiff(samples$sample, colnames(m))
  if (length(miss)) stop("samples missing from count matrix: ", paste(miss, collapse = ", "))
  m <- round(as.matrix(m[, samples$sample, drop = FALSE]))
  storage.mode(m) <- "numeric"
  m
}

# protein intensities on the LINEAR scale with NA for missing/zero (features x samples)
# returns list(m, gene, n_removed)
load_protein <- function(type, path, samples) {
  n_removed <- c(reverse = 0, contaminant = 0, site = 0)
  if (type == "protein_lfq") {
    pg <- read.delim(path, check.names = FALSE, quote = "", comment.char = "", stringsAsFactors = FALSE)
    flag <- function(col) { f <- if (col %in% names(pg)) pg[[col]] == "+" else rep(FALSE, nrow(pg)); f[is.na(f)] <- FALSE; f }
    n_removed <- c(reverse = sum(flag("Reverse")), contaminant = sum(flag("Potential contaminant")),
                   site = sum(flag("Only identified by site")))
    drop <- flag("Reverse") | flag("Potential contaminant") | flag("Only identified by site")
    pg <- pg[!drop, , drop = FALSE]
    cols <- paste0("LFQ intensity ", samples$sample)
    miss <- setdiff(cols, names(pg))
    if (length(miss)) stop("columns missing from proteinGroups.txt: ", paste(miss, collapse = ", "))
    m <- as.matrix(pg[, cols, drop = FALSE])
    ids <- sub(";.*", "", pg[["Protein IDs"]])
    gene <- if ("Gene names" %in% names(pg)) sub(";.*", "", pg[["Gene names"]]) else if ("Fasta headers" %in% names(pg)) ifelse(grepl(" GN=", sub(";.*", "", pg[["Fasta headers"]])), sub(" .*", "", sub(".* GN=", "", sub(";.*", "", pg[["Fasta headers"]]))), "") else rep("", nrow(pg))
  } else if (type == "protein_matrix") {
    x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
    ids <- as.character(x[[1]])
    gene <- if ("gene_symbol" %in% names(x)) as.character(x[["gene_symbol"]]) else rep("", nrow(x))
    miss <- setdiff(samples$sample, names(x))
    if (length(miss)) stop("samples missing from matrix: ", paste(miss, collapse = ", "))
    m <- as.matrix(x[, samples$sample, drop = FALSE])
  } else stop("unknown protein type: ", type)
  storage.mode(m) <- "numeric"
  colnames(m) <- samples$sample
  rownames(m) <- make.unique(ids)
  m[!is.finite(m) | m <= 0] <- NA
  gene[is.na(gene)] <- ""
  list(m = m, gene = gene, n_removed = n_removed)
}

group_colours <- function(grp) {
  lv <- levels(grp)
  cols <- if (length(lv) <= 8) RColorBrewer::brewer.pal(max(3, length(lv)), "Set2")[seq_along(lv)] else scales::hue_pal()(length(lv))
  setNames(cols, lv)
}

# PCA of a features x samples matrix -> list(plot, scree, var)
pca_plot <- function(mat, grp, title) {
  mat <- mat[apply(mat, 1, function(r) all(is.finite(r)) && var(r) > 0), , drop = FALSE]
  if (nrow(mat) < 3 || ncol(mat) < 3) return(NULL)
  pc <- prcomp(t(mat), center = TRUE, scale. = TRUE)
  v <- 100 * pc$sdev^2 / sum(pc$sdev^2)
  d <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], Group = grp, Sample = colnames(mat))
  p <- ggplot2::ggplot(d, ggplot2::aes(PC1, PC2, colour = Group, label = Sample)) +
    ggplot2::geom_point(size = 3.5, alpha = 0.85) +
    ggplot2::geom_text(vjust = -0.9, size = 2.6, check_overlap = TRUE, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = group_colours(grp)) +
    ggplot2::labs(title = title, x = sprintf("PC1 (%.1f%%)", v[1]), y = sprintf("PC2 (%.1f%%)", v[2])) +
    ggplot2::theme_minimal(base_size = 11)
  k <- min(10, length(v))
  sc <- ggplot2::ggplot(data.frame(PC = seq_len(k), var = v[seq_len(k)]), ggplot2::aes(PC, var)) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 2.5) +
    ggplot2::scale_x_continuous(breaks = seq_len(k)) +
    ggplot2::labs(title = paste(title, "- scree"), x = "Principal component", y = "% variance") +
    ggplot2::theme_minimal(base_size = 11)
  list(plot = p, scree = sc, var = v)
}
