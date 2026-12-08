#!/usr/bin/env Rscript
# Per-study differential analysis -> ONE standardised table.
#
# Output columns (all later steps rely on these):
#   feature_id, gene_symbol, log2FC, SE, pvalue, padj, n_case, n_control, study, omic, contrast
#
# Types (--type):
#   mirna_counts   raw count matrix (features x samples) -> edgeR quasi-likelihood
#   protein_lfq    MaxQuant proteinGroups.txt ("LFQ intensity <sample>" columns) -> limma
#   protein_matrix generic intensity matrix (TMT, DIA, anything), first column = feature id,
#                  optional column "gene_symbol" -> limma
#   precomputed    a table that already has feature_id, log2FC, SE (other columns optional)
#
# Sample sheet (--samples): tab-separated, columns: sample, group, [batch]
#   case/control are group labels; several case labels can be pooled: --case subclinical,clinical
#   Like the lab's small-RNA protocol, the model is fitted on ALL groups in the sample sheet
#   (~0 + group, optional batch), so dispersion/variance use every sample, and the requested
#   contrast is then tested: mean(case groups) - mean(control groups). Three-group studies
#   (healthy / subclinical / clinical) therefore give one row in studies.tsv per contrast.
#   Remove sample-sheet rows for groups you do NOT want in the model.
#
# Example:
#   Rscript de_study.R --study mirA --type mirna_counts --matrix counts.tsv --samples samples.tsv \
#       --case mastitis --control healthy --contrast mastitis_vs_healthy --out de/mirA.tsv

suppressPackageStartupMessages({
  library(limma)
  library(edgeR)
})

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

study    <- need("study")
type     <- need("type")
out      <- need("out")
contrast <- opt("contrast", "case_vs_control")
omic     <- if (type == "mirna_counts") opt("omic", "mirna") else if (type == "precomputed") opt("omic", "unknown") else "protein"

write_standard <- function(df) {
  df$study <- study
  df$omic <- omic
  df$contrast <- contrast
  cols <- c("feature_id", "gene_symbol", "log2FC", "SE", "pvalue", "padj",
            "n_case", "n_control", "study", "omic", "contrast")
  for (cl in cols) if (!cl %in% names(df)) df[[cl]] <- NA
  df$gene_symbol[is.na(df$gene_symbol)] <- ""
  df <- df[, cols]
  dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
  write.table(df, out, sep = "\t", quote = FALSE, row.names = FALSE)
  message(study, ": wrote ", nrow(df), " features to ", out)
}

# ---------------------------------------------------------------- precomputed
if (type == "precomputed") {
  x <- read.delim(need("matrix"), stringsAsFactors = FALSE, check.names = FALSE)
  req <- c("feature_id", "log2FC", "SE")
  if (!all(req %in% names(x))) stop("precomputed table needs columns: ", paste(req, collapse = ", "))
  write_standard(x)
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------- samples
samples <- read.delim(need("samples"), stringsAsFactors = FALSE, check.names = FALSE)
# accept the lab's sampleInfo.tsv (sampleID, group, DEgroup, ...) as well as sample/group.
# --group-col picks the column holding the group labels (default: condition, then DEgroup, Group, group)
names(samples)[tolower(names(samples)) %in% c("sampleid", "sample_id")] <- "sample"
gcol <- opt("group-col", "")
cands <- c("condition", "DEgroup", "Group", "group")
if (!nzchar(gcol)) gcol <- cands[cands %in% names(samples)][1]
if (is.na(gcol) || !gcol %in% names(samples)) stop("no group column found (tried ", paste(cands, collapse = ", "), ")")
if (gcol != "group") samples$group <- samples[[gcol]]
if (!all(c("sample", "group") %in% names(samples))) stop("sample sheet needs columns: sample (or sampleID), group")
message(study, ": using group column '", gcol, "'")
case_levels <- trimws(strsplit(need("case"), ",")[[1]])
ctrl_levels <- trimws(strsplit(need("control"), ",")[[1]])
samples$group <- trimws(as.character(samples$group))

# Repeated measurements: if the sample sheet has a `unit` column (e.g. cow_quarter) and several samples share a unit,
# their raw counts are SUMMED into one pseudo-sample per unit (miRNA counts only), so that repeats of the same animal
# or quarter (e.g. three days) are not counted as independent replicates. Samples in a unit must share group and batch.
agg_map <- setNames(as.list(samples$sample), samples$sample)
if (type == "mirna_counts" && "unit" %in% names(samples) && anyDuplicated(samples$unit)) {
  u <- as.character(samples$unit)
  for (cl in intersect(c("group", "batch"), names(samples))) {
    chk <- tapply(as.character(samples[[cl]]), u, function(g) length(unique(g)))
    if (any(chk > 1)) stop("samples sharing a unit must have the same ", cl)
  }
  agg_map <- split(samples$sample, factor(u, levels = unique(u)))
  samples <- samples[!duplicated(u), , drop = FALSE]
  samples$sample <- unique(u)
  message(study, ": counts summed over repeats -> ", nrow(samples), " units from ", length(unlist(agg_map)), " samples")
}
missing_groups <- setdiff(c(case_levels, ctrl_levels), samples$group)
if (length(missing_groups)) stop("groups not in sample sheet: ", paste(missing_groups, collapse = ", "))
if (length(intersect(case_levels, ctrl_levels))) stop("a group cannot be both case and control")
samples$grp <- factor(make.names(samples$group))
lvl_map <- setNames(levels(samples$grp), levels(samples$grp))
case_id <- make.names(case_levels)
ctrl_id <- make.names(ctrl_levels)
is_case <- samples$grp %in% case_id
is_ctrl <- samples$grp %in% ctrl_id
n_case <- sum(is_case)
n_ctrl <- sum(is_ctrl)
message(study, ": groups in model: ", paste(sprintf("%s (n=%d)", levels(samples$grp), table(samples$grp)), collapse = ", "))
message(study, ": contrast ", contrast, " = mean(", paste(case_levels, collapse = "+"), ") - mean(",
        paste(ctrl_levels, collapse = "+"), "): ", n_case, " case vs ", n_ctrl, " control samples")
if (n_case < 2 || n_ctrl < 2) stop("need at least 2 samples per group (found ", n_case, " vs ", n_ctrl, ")")

# design ~0 + group, with optional batch (e.g. cow or TMT plex)
make_cvec <- function(cn) {
  cv <- setNames(rep(0, length(cn)), cn)
  cv[case_id] <- 1 / length(case_id)
  cv[ctrl_id] <- -1 / length(ctrl_id)
  cv
}
is_estimable <- function(X, cv) {         # is the contrast cv a function the design can actually estimate?
  sv <- svd(X)
  r <- sum(sv$d > 1e-8 * sv$d[1])
  V <- sv$v[, seq_len(r), drop = FALSE]
  all(abs(cv - V %*% crossprod(V, cv)) < 1e-8)
}
design <- model.matrix(~ 0 + grp, samples)
colnames(design) <- sub("^grp", "", colnames(design))
if ("batch" %in% names(samples) && length(unique(samples$batch)) > 1) {
  samples$batch <- factor(samples$batch)
  d2 <- model.matrix(~ 0 + grp + batch, samples)
  colnames(d2) <- sub("^grp", "", colnames(d2))
  cv2 <- make_cvec(colnames(d2))
  redundant <- nonEstimable(d2)
  if (is.null(redundant)) {
    design <- d2
    message(study, ": batch included in the model")
  } else if (is_estimable(d2, cv2) && all(cv2[redundant] == 0)) {
    # e.g. animals nested within a group: some columns are redundant, but THIS contrast is still estimable
    # (like a within-animal comparison); dropping redundant columns does not change it
    design <- d2[, setdiff(colnames(d2), redundant), drop = FALSE]
    message(study, ": batch included; dropped redundant columns: ", paste(redundant, collapse = ", "))
  } else {
    message(study, ": batch cannot be separated from group for this contrast; fitting without batch")
  }
}
rownames(design) <- samples$sample
cvec <- make_cvec(colnames(design))

# ---------------------------------------------------------------- miRNA counts
if (type == "mirna_counts") {
  m <- read.delim(need("matrix"), row.names = 1, check.names = FALSE)
  # same header cleanup as the lab script: leading "X" added by R, "." -> "-"
  orig_ids <- unlist(agg_map, use.names = FALSE)
  if (!all(orig_ids %in% colnames(m))) {
    cn <- gsub("\\.", "-", sub("^X", "", colnames(m)))
    if (all(orig_ids %in% cn)) colnames(m) <- cn
  }
  miss <- setdiff(orig_ids, colnames(m))
  if (length(miss)) stop("samples missing from count matrix: ", paste(miss, collapse = ", "))
  m <- round(as.matrix(m[, orig_ids, drop = FALSE]))
  storage.mode(m) <- "numeric"
  if (length(agg_map) < length(orig_ids)) {
    feat <- rownames(m)
    m <- vapply(agg_map, function(ids) rowSums(m[, ids, drop = FALSE]), numeric(nrow(m)))
    rownames(m) <- feat
    colnames(m) <- names(agg_map)
  }

  method <- opt("method", "edger")                   # edger | deseq2
  y <- DGEList(counts = m, group = samples$grp)
  # same thresholds as the lab protocol (min.count = 10, min.total.count = 15); the SAME
  # filtered feature set is used for edgeR and DESeq2 so the two methods are comparable
  keep <- filterByExpr(y, design = design,
                       min.count = as.numeric(opt("min-count", "10")),
                       min.total.count = as.numeric(opt("min-total-count", "15")))
  message(study, ": keeping ", sum(keep), " of ", length(keep), " miRNAs after low-count filter (method: ", method, ")")

  if (method == "edger") {
    y <- y[keep, , keep.lib.sizes = FALSE]
    y <- calcNormFactors(y, method = "TMM")
    y <- estimateDisp(y, design, robust = TRUE)
    fit <- glmQLFit(y, design, robust = TRUE)
    qlf <- glmQLFTest(fit, contrast = cvec)
    tt <- topTags(qlf, n = Inf, sort.by = "none")$table
    # model diagnostics (BCV and mean-difference plot); never allowed to stop the DE
    pd <- opt("plotdir", "")
    if (nzchar(pd)) tryCatch({
      dir.create(pd, recursive = TRUE, showWarnings = FALSE)
      png(file.path(pd, "edger_BCV.png"), width = 1000, height = 800, res = 200)
      plotBCV(y, main = paste("edgeR BCV -", study))
      dev.off()
      png(file.path(pd, "edger_MD.png"), width = 1000, height = 800, res = 200)
      plotMD(qlf, main = paste("edgeR MD -", study, contrast)); abline(h = c(-1, 1), col = "blue", lty = 2)
      dev.off()
    }, error = function(e) { while (dev.cur() > 1) dev.off(); message("diagnostic plots skipped: ", conditionMessage(e)) })

    # For a 1-df test F = t^2, so the equivalent standard error is |logFC| / sqrt(F)
    se <- abs(tt$logFC) / sqrt(tt$F)
    se[!is.finite(se) | se <= 0] <- NA
    res <- data.frame(feature_id = rownames(tt), gene_symbol = "",
                      log2FC = tt$logFC, SE = se, pvalue = tt$PValue, padj = tt$FDR,
                      n_case = n_case, n_control = n_ctrl, stringsAsFactors = FALSE)
  } else if (method == "deseq2") {
    suppressPackageStartupMessages(library(DESeq2))
    cd <- data.frame(grp = samples$grp, row.names = samples$sample)
    dds <- DESeqDataSetFromMatrix(countData = m[keep, , drop = FALSE], colData = cd, design = design)
    dds <- DESeq(dds, betaPrior = FALSE, quiet = TRUE)
    if (!identical(resultsNames(dds), names(cvec)))
      stop("DESeq2 coefficient names do not match the contrast vector")
    rr <- results(dds, contrast = unname(cvec))
    r <- as.data.frame(rr)
    pd <- opt("plotdir", "")
    if (nzchar(pd)) tryCatch({
      dir.create(pd, recursive = TRUE, showWarnings = FALSE)
      png(file.path(pd, "deseq2_dispersion.png"), width = 1000, height = 800, res = 200)
      plotDispEsts(dds, main = paste("DESeq2 dispersion -", study))
      dev.off()
      png(file.path(pd, "deseq2_MA.png"), width = 1000, height = 800, res = 200)
      plotMA(rr, main = paste("DESeq2 MA -", study, contrast), ylim = c(-5, 5))
      dev.off()
    }, error = function(e) { while (dev.cur() > 1) dev.off(); message("diagnostic plots skipped: ", conditionMessage(e)) })
    # lfcSE is the Wald standard error of the contrast, used directly in the meta-analysis
    res <- data.frame(feature_id = rownames(r), gene_symbol = "",
                      log2FC = r$log2FoldChange, SE = r$lfcSE, pvalue = r$pvalue, padj = r$padj,
                      n_case = n_case, n_control = n_ctrl, stringsAsFactors = FALSE)
  } else {
    stop("--method must be edger or deseq2 for mirna_counts")
  }
  res <- res[is.finite(res$log2FC) & is.finite(res$SE) & res$SE > 0, ]
  write_standard(res)
  quit(save = "no", status = 0)
}

# ---------------------------------------------------------------- proteins
min_valid <- as.numeric(opt("min-valid", "0.7"))   # fraction of valid values needed in >=1 group
normalize <- opt("normalize", "median")            # median | none
do_log2   <- opt("log2", "yes")                    # yes | no (protein_matrix only)

if (type == "protein_lfq") {
  pg <- read.delim(need("matrix"), check.names = FALSE, quote = "", comment.char = "",
                   stringsAsFactors = FALSE)
  flag <- function(col) if (col %in% names(pg)) pg[[col]] == "+" else rep(FALSE, nrow(pg))
  drop <- flag("Reverse") | flag("Potential contaminant") | flag("Only identified by site")
  drop[is.na(drop)] <- FALSE
  pg <- pg[!drop, , drop = FALSE]
  cols <- paste0("LFQ intensity ", samples$sample)
  miss <- setdiff(cols, names(pg))
  if (length(miss)) stop("columns missing from proteinGroups.txt: ", paste(miss, collapse = ", "))
  m <- as.matrix(pg[, cols, drop = FALSE])
  storage.mode(m) <- "numeric"
  colnames(m) <- samples$sample
  ids <- sub(";.*", "", pg[["Protein IDs"]])
  gene <- if ("Gene names" %in% names(pg)) sub(";.*", "", pg[["Gene names"]]) else if ("Fasta headers" %in% names(pg)) ifelse(grepl(" GN=", sub(";.*", "", pg[["Fasta headers"]])), sub(" .*", "", sub(".* GN=", "", sub(";.*", "", pg[["Fasta headers"]]))), "") else rep("", nrow(pg))
  rownames(m) <- make.unique(ids)
  do_log2 <- "yes"
} else if (type == "protein_matrix") {
  x <- read.delim(need("matrix"), check.names = FALSE, stringsAsFactors = FALSE)
  ids <- as.character(x[[1]])
  gene <- if ("gene_symbol" %in% names(x)) as.character(x[["gene_symbol"]]) else rep("", nrow(x))
  miss <- setdiff(samples$sample, names(x))
  if (length(miss)) stop("samples missing from matrix: ", paste(miss, collapse = ", "))
  m <- as.matrix(x[, samples$sample, drop = FALSE])
  storage.mode(m) <- "numeric"
  rownames(m) <- make.unique(ids)
} else {
  stop("unknown --type: ", type)
}
gene[is.na(gene)] <- ""

m[!is.finite(m)] <- NA
if (do_log2 == "yes") {
  m[!is.na(m) & m <= 0] <- NA
  m <- log2(m)
}
if (normalize == "median") {
  med <- apply(m, 2, median, na.rm = TRUE)
  m <- sweep(m, 2, med - mean(med), "-")
}

v_case <- rowSums(!is.na(m[, is_case, drop = FALSE]))
v_ctrl <- rowSums(!is.na(m[, is_ctrl, drop = FALSE]))
keep <- v_case >= 2 & v_ctrl >= 2 &
  (v_case >= max(2, ceiling(min_valid * n_case)) | v_ctrl >= max(2, ceiling(min_valid * n_ctrl)))
message(study, ": keeping ", sum(keep), " of ", length(keep), " proteins after missing-value filter")
# QC: which proteins were dropped, and why (table + dot plot of valid values in cases vs controls)
pd_prot <- opt("plotdir", "")
if (nzchar(pd_prot)) {
  dir.create(pd_prot, recursive = TRUE, showWarnings = FALSE)
  reason <- ifelse(keep, "kept",
            ifelse(v_case == 0 & v_ctrl > 0, "absent in all cases",
            ifelse(v_ctrl == 0 & v_case > 0, "absent in all controls",
            ifelse(v_case == 0 & v_ctrl == 0, "no values",
                   "too few valid values"))))
  dropped <- data.frame(feature_id = rownames(m), gene_symbol = gene, valid_case = v_case, n_case = n_case,
                        valid_control = v_ctrl, n_control = n_ctrl, reason = reason, stringsAsFactors = FALSE)
  dropped <- dropped[dropped$reason != "kept", ]
  dropped <- dropped[order(dropped$reason, -pmax(dropped$valid_case, dropped$valid_control)), ]
  write.table(dropped, file.path(pd_prot, "proteins_dropped.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  message(study, ": dropped proteins ", paste(names(table(reason[reason != "kept"])), table(reason[reason != "kept"]), sep = "=", collapse = "; "))
  try({
    pdf(file.path(pd_prot, "proteins_dropped.pdf"), width = 7, height = 6)
    cols <- c(kept = "grey55", "absent in all cases" = "#B4410C", "absent in all controls" = "#0E6B63",
              "no values" = "black", "too few valid values" = "#D9A400")
    set.seed(1)
    plot(jitter(v_ctrl / n_ctrl * 100, 1.5), jitter(v_case / n_case * 100, 1.5), pch = 16, cex = 0.7,
         col = adjustcolor(cols[reason], 0.6), xlab = paste0("% valid values in controls (n=", n_ctrl, ")"),
         ylab = paste0("% valid values in cases (n=", n_case, ")"), main = paste0(study, ": ", contrast))
    abline(h = min_valid * 100, v = min_valid * 100, lty = 3, col = "grey70")
    tb <- table(factor(reason, levels = names(cols)))
    legend("bottomright", bty = "n", pt.cex = 1, pch = 16, col = cols, legend = paste0(names(cols), " (", tb, ")"))
    dev.off()
  }, silent = TRUE)
}
m <- m[keep, , drop = FALSE]
gene <- gene[keep]

fit <- lmFit(m, design)
fit <- contrasts.fit(fit, matrix(cvec, ncol = 1, dimnames = list(names(cvec), "ctr")))
fit <- eBayes(fit, trend = TRUE, robust = TRUE)
tt <- topTable(fit, coef = "ctr", number = Inf, sort.by = "none")
se <- fit$stdev.unscaled[, "ctr"] * sqrt(fit$s2.post)
res <- data.frame(feature_id = rownames(tt), gene_symbol = gene,
                  log2FC = tt$logFC, SE = as.numeric(se), pvalue = tt$P.Value, padj = tt$adj.P.Val,
                  n_case = n_case, n_control = n_ctrl, stringsAsFactors = FALSE)
res <- res[is.finite(res$log2FC) & is.finite(res$SE) & res$SE > 0, ]
write_standard(res)
