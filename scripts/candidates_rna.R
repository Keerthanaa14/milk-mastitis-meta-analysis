#!/usr/bin/env Rscript
# Tiered candidate list for ONE RNA class (miRNA, novel, reference, tRNA) and ONE contrast.
# Same tier rules as integrate_omics.R (no protein or target table needed):
#   Tier 1  FDR < --fdr, |log2FC| >= --min-log2fc, same direction in every study, I2 <= --max-i2,
#           leave-one-out robust (if testable), in >= --tier1-min-studies studies
#   Tier 2  FDR < --fdr, |log2FC| >= --min-log2fc, same direction in every study
#   Tier 3  nominal p < 0.05 (primary model), same direction in every study
# With --second (the meta table of the other DE method) tier 1 and 2 are kept only if that method also has
# FDR < --fdr and the same direction; otherwise they are demoted to tier 3.
#
#   Rscript candidates_rna.R --first results/meta/trna__x.edger.tsv --second results/meta/trna__x.deseq2.tsv \
#       --class trna --out results/candidates_rna/trna__x.candidates.tsv
args <- commandArgs(trailingOnly = TRUE)
opt <- function(key, default = NULL) { i <- which(args == paste0("--", key)); if (!length(i)) default else args[i[1] + 1] }
first <- opt("first"); second <- opt("second", ""); cls <- opt("class", "rna"); out <- opt("out")
if (is.null(first) || is.null(out)) stop("need --first and --out")
fdr_thr <- as.numeric(opt("fdr", "0.05")); min_lfc <- as.numeric(opt("min-log2fc", "0.58"))
max_i2 <- as.numeric(opt("max-i2", "50")); tier1_min <- as.integer(opt("tier1-min-studies", "3"))

x <- read.delim(first, stringsAsFactors = FALSE, check.names = FALSE)
sig  <- !is.na(x$fdr) & x$fdr < fdr_thr & abs(x$log2FC) >= min_lfc
cons <- !is.na(x$direction_consistent) & x$direction_consistent
loo_ok <- is.na(x$loo_robust) | x$loo_robust
i2_ok <- is.na(x$I2) | x$I2 <= max_i2
x$tier <- ifelse(sig & cons & i2_ok & loo_ok & x$n_studies >= tier1_min, 1L,
           ifelse(sig & cons, 2L, ifelse(!is.na(x$primary_p) & x$primary_p < 0.05 & cons, 3L, NA_integer_)))

x$second_method_agrees <- NA; x$fdr_second_method <- NA_real_
if (nzchar(second) && file.exists(second)) {
  m2 <- read.delim(second, stringsAsFactors = FALSE, check.names = FALSE)
  i <- match(x$feature, m2$feature)
  x$fdr_second_method <- m2$fdr[i]
  x$second_method_agrees <- !is.na(x$fdr_second_method) & x$fdr_second_method < fdr_thr & sign(m2$log2FC[i]) == sign(x$log2FC)
  dem <- !is.na(x$tier) & x$tier <= 2L & !x$second_method_agrees
  message(cls, ": ", sum(dem), " tier 1/2 features demoted to tier 3 (second method does not confirm)")
  x$tier[dem] <- 3L
}
x <- x[!is.na(x$tier), ]
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
if (nrow(x) == 0) {
  res <- data.frame()
} else {
  res <- data.frame(rna_class = cls, feature = x$feature, log2FC = x$log2FC, fold_change = 2^x$log2FC,
                    direction = ifelse(x$log2FC > 0, "up", "down"), fdr = x$fdr,
                    fdr_HK = if ("fdr_HK" %in% names(x)) x$fdr_HK else NA, I2 = x$I2, n_studies = x$n_studies,
                    direction_consistent = x$direction_consistent, loo_robust = x$loo_robust,
                    second_method_agrees = x$second_method_agrees, fdr_second_method = x$fdr_second_method,
                    tier = x$tier, stringsAsFactors = FALSE)
  res <- res[order(res$tier, res$fdr), ]
}
write.table(res, out, sep = "\t", quote = FALSE, row.names = FALSE)
message(cls, ": tiers ", paste(names(table(res$tier)), table(res$tier), sep = "=", collapse = " "), " -> ", out)
