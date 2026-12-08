#!/usr/bin/env Rscript
# Meta-analysis of per-study differential results (one omic, one contrast).
#
# Input : standardised per-study tables from de_study.R (feature_id, gene_symbol, log2FC, SE, ...)
# Method: inverse-variance random-effects model on log2FC (metafor, REML), with
#         - fixed-effect and Hartung-Knapp (knha) versions alongside,
#         - heterogeneity (tau2, I2, Cochran Q),
#         - direction consistency, weighted Stouffer Z (a cross-check),
#         - leave-one-study-out robustness (when >= 3 studies),
#         - Benjamini-Hochberg FDR on the chosen primary p-value.
#
# Example:
#   Rscript meta_analysis.R --files de/a.tsv,de/b.tsv,de/c.tsv --studies a,b,c \
#       --omic mirna --out meta/mirna.tsv --forest-pdf meta/mirna_forest.pdf

suppressPackageStartupMessages(library(metafor))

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

files       <- strsplit(need("files"), ",")[[1]]
studies     <- strsplit(need("studies"), ",")[[1]]
omic        <- need("omic")
out         <- need("out")
min_studies <- as.integer(opt("min-studies", "2"))
primary     <- opt("primary", "RE")            # RE | HK | FE | Stouffer
forest_n    <- as.integer(opt("forest", "20"))
forest_pdf  <- opt("forest-pdf", NULL)
if (length(files) != length(studies)) stop("--files and --studies must have the same length")
if (min_studies < 2) stop("--min-studies must be >= 2")

# ---------------------------------------------------------------- load
d <- do.call(rbind, lapply(seq_along(files), function(i) {
  x <- read.delim(files[i], stringsAsFactors = FALSE, check.names = FALSE)
  for (cl in c("gene_symbol", "pvalue", "n_case", "n_control"))
    if (!cl %in% names(x)) x[[cl]] <- NA
  x$study <- studies[i]
  x[, c("feature_id", "gene_symbol", "log2FC", "SE", "pvalue", "n_case", "n_control", "study")]
}))

species_prefix <- "^(bta|hsa|mmu|rno|ssc|oar|chi|cfa|eca|gga|bbu|ptr|ocu)-"
norm_key <- function(id, gene, omic) {
  id <- as.character(id)
  gene <- as.character(gene)
  gene[is.na(gene)] <- ""
  if (omic == "mirna") {
    sub(species_prefix, "", tolower(trimws(id)))
  } else {
    k <- ifelse(nzchar(trimws(gene)), gene, id)
    toupper(trimws(sub(";.*", "", k)))
  }
}
d$key <- norm_key(d$feature_id, d$gene_symbol, omic)

# derive SE from p-value where SE is missing
bad <- is.na(d$SE) & !is.na(d$pvalue) & !is.na(d$log2FC)
if (any(bad)) {
  z <- qnorm(pmin(pmax(d$pvalue[bad], 1e-300), 0.999999) / 2, lower.tail = FALSE)
  d$SE[bad] <- abs(d$log2FC[bad]) / z
}
d <- d[is.finite(d$log2FC) & is.finite(d$SE) & d$SE > 0 & nzchar(d$key), ]

# one row per study and feature: keep the most precise estimate
d <- d[order(d$key, d$study, d$SE), ]
d <- d[!duplicated(paste(d$key, d$study, sep = "\r")), ]
message("studies: ", paste(studies, collapse = ", "), "; unique features: ", length(unique(d$key)))

# ---------------------------------------------------------------- helpers
fit_one <- function(y, se, method = "REML", test = "z") {
  tryCatch(
    rma.uni(yi = y, sei = se, method = method, test = test,
            control = list(maxiter = 1000, stepadj = 0.5)),
    error = function(e) tryCatch(
      rma.uni(yi = y, sei = se, method = "DL", test = test),
      error = function(e2) NULL)
  )
}

meta_one <- function(g) {
  k <- nrow(g)
  if (k < min_studies) return(NULL)
  y <- g$log2FC
  se <- g$SE
  re <- fit_one(y, se, "REML", "z")
  if (is.null(re)) return(NULL)
  hk <- fit_one(y, se, "REML", "knha")
  fe <- rma.uni(yi = y, sei = se, method = "FE")

  n_i <- g$n_case + g$n_control
  w <- sqrt(ifelse(is.na(n_i) | n_i < 1, 1, n_i))
  zs <- sum(w * (y / se)) / sqrt(sum(w^2))

  loo <- NA
  if (k >= 3) {
    loo <- all(vapply(seq_len(k), function(j) {
      f <- fit_one(y[-j], se[-j], "REML", "z")
      !is.null(f) && sign(as.numeric(f$beta)) == sign(as.numeric(re$beta)) && f$pval < 0.05
    }, logical(1)))
  }
  s <- sign(y[y != 0])
  data.frame(
    feature = g$key[1], n_studies = k, studies = paste(g$study, collapse = ","),
    log2FC_RE = as.numeric(re$beta), SE_RE = re$se, ci_lb = re$ci.lb, ci_ub = re$ci.ub,
    p_RE = re$pval,
    p_HK = if (is.null(hk)) NA else hk$pval,
    log2FC_FE = as.numeric(fe$beta), p_FE = fe$pval,
    tau2 = re$tau2, I2 = if (is.null(re$I2)) NA else re$I2, Q = re$QE, p_Q = re$QEp,
    n_up = sum(y > 0), n_down = sum(y < 0),
    direction_consistent = length(s) > 0 && length(unique(s)) == 1,
    stouffer_z = zs, p_Stouffer = 2 * pnorm(-abs(zs)),
    loo_robust = loo,
    stringsAsFactors = FALSE
  )
}

# ---------------------------------------------------------------- run
res <- do.call(rbind, lapply(split(d, d$key), meta_one))
if (is.null(res) || nrow(res) == 0) stop("no features present in >= ", min_studies, " studies")
rownames(res) <- NULL

p_primary <- switch(primary, RE = res$p_RE, HK = res$p_HK, FE = res$p_FE,
                    Stouffer = res$p_Stouffer, stop("--primary must be RE, HK, FE or Stouffer"))
res$log2FC <- if (primary == "FE") res$log2FC_FE else res$log2FC_RE
res$primary_p <- p_primary
res$fdr <- p.adjust(p_primary, method = "BH")
res$primary_model <- primary
# both models always reported side by side (compare_models.R summarises them)
res$fdr_RE <- p.adjust(res$p_RE, method = "BH")
res$fdr_HK <- p.adjust(res$p_HK, method = "BH")

# per-study log2FC columns, for inspection
wide <- tapply(d$log2FC, list(d$key, d$study), function(x) x[1])
colnames(wide) <- paste0("log2FC__", colnames(wide))
res <- cbind(res, wide[res$feature, , drop = FALSE])

res <- res[order(res$fdr, res$primary_p), ]
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
message("wrote ", nrow(res), " features; FDR<0.05: ", sum(res$fdr < 0.05, na.rm = TRUE), " -> ", out)

# ---------------------------------------------------------------- forest plots
if (!is.null(forest_pdf) && forest_n > 0) {
  top <- head(res$feature, forest_n)
  pdf(forest_pdf, width = 7, height = 4)
  for (f in top) {
    g <- d[d$key == f, ]
    fit <- fit_one(g$log2FC, g$SE, "REML", "z")
    if (is.null(fit)) next
    forest(fit, slab = g$study, xlab = "log2 fold change (case vs control)")
    mtext(f, side = 3, line = 0.5, font = 2)
  }
  dev.off()
}
