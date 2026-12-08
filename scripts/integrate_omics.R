#!/usr/bin/env Rscript
# Combine the miRNA and protein meta-analyses into a ranked biomarker candidate list.
#
# Evidence tiers (applied to each omic separately):
#   Tier 1  FDR < --fdr, |log2FC| >= --min-log2fc, same direction in every study,
#           I2 <= --max-i2, leave-one-out robust (if testable), in >= --tier1-min-studies studies
#   Tier 2  FDR < --fdr, |log2FC| >= --min-log2fc, same direction in every study
#   Tier 3  nominal p < 0.05 (primary model), same direction in every study
#
# Two-method rule (miRNA): if --mirna-second is given (the meta-analysis of the same studies with the
# other DE method, e.g. edgeR primary / DESeq2 second), a miRNA only keeps tier 1 or 2 when the second
# method ALSO has FDR < --fdr and the same direction. Otherwise it is demoted to tier 3 and flagged
# second_method_agrees = FALSE, so unconfirmed hits stay visible but are never top candidates.
#
# Cross-omics support (optional, needs a miRNA->gene target table with columns: mirna, gene):
#   a significant miRNA and a measured target protein that moves in the OPPOSITE direction
#   (nominal p < 0.05) count as an "inverse pair". Per-miRNA Fisher test asks whether its
#   measured targets are enriched for inverse proteins vs all other measured proteins.
#
# Example:
#   Rscript integrate_omics.R --mirna meta/mirna.tsv --protein meta/protein.tsv \
#       --targets targets.tsv --outdir integration/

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

mir_file  <- need("mirna")
prot_file <- need("protein")
outdir    <- need("outdir")
targets   <- opt("targets", "")
fdr_thr   <- as.numeric(opt("fdr", "0.05"))
min_lfc   <- as.numeric(opt("min-log2fc", "0.58"))
max_i2    <- as.numeric(opt("max-i2", "50"))
tier1_min <- as.integer(opt("tier1-min-studies", "3"))
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

mir  <- read.delim(mir_file, stringsAsFactors = FALSE, check.names = FALSE)
prot <- read.delim(prot_file, stringsAsFactors = FALSE, check.names = FALSE)

assign_tier <- function(x) {
  sig  <- !is.na(x$fdr) & x$fdr < fdr_thr & abs(x$log2FC) >= min_lfc
  cons <- !is.na(x$direction_consistent) & x$direction_consistent
  loo_ok <- is.na(x$loo_robust) | x$loo_robust
  i2_ok <- is.na(x$I2) | x$I2 <= max_i2
  t1 <- sig & cons & i2_ok & loo_ok & x$n_studies >= tier1_min
  t2 <- sig & cons
  t3 <- !is.na(x$primary_p) & x$primary_p < 0.05 & cons
  ifelse(t1, 1L, ifelse(t2, 2L, ifelse(t3, 3L, NA_integer_)))
}
mir$tier  <- assign_tier(mir)
prot$tier <- assign_tier(prot)

mir2_file <- opt("mirna-second", "")
mir$second_method_agrees <- NA
mir$fdr_second <- NA_real_
mir$log2FC_second <- NA_real_
if (nzchar(mir2_file) && file.exists(mir2_file)) {
  m2 <- read.delim(mir2_file, stringsAsFactors = FALSE, check.names = FALSE)
  idx <- match(mir$feature, m2$feature)
  mir$fdr_second <- m2$fdr[idx]
  mir$log2FC_second <- m2$log2FC[idx]
  mir$second_method_agrees <- !is.na(mir$fdr_second) & mir$fdr_second < fdr_thr &
    sign(mir$log2FC_second) == sign(mir$log2FC)
  demote <- !is.na(mir$tier) & mir$tier <= 2L & !mir$second_method_agrees
  message("miRNAs demoted to tier 3 (not confirmed by the second DE method): ", sum(demote))
  mir$tier[demote] <- 3L
} else {
  message("no --mirna-second given: miRNA candidates are from a single DE method")
}
prot$second_method_agrees <- NA
prot$fdr_second <- NA_real_
prot$log2FC_second <- NA_real_
mir$direction  <- ifelse(mir$log2FC > 0, "up", "down")
prot$direction <- ifelse(prot$log2FC > 0, "up", "down")

# ---------------------------------------------------------------- miRNA -> protein pairs
pairs <- NULL
fisher_tab <- NULL
mir$inverse_targets <- ""
prot$inverse_mirnas <- ""
mir$n_inverse_targets <- 0L
prot$n_inverse_mirnas <- 0L

if (nzchar(targets) && file.exists(targets)) {
  tg <- read.delim(targets, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("mirna", "gene") %in% names(tg))) stop("targets table needs columns: mirna, gene")
  species_prefix <- "^(bta|hsa|mmu|rno|ssc|oar|chi|cfa|eca|gga|bbu|ptr|ocu)-"
  tg$mirna <- sub(species_prefix, "", tolower(trimws(tg$mirna)))
  tg$gene  <- toupper(trimws(tg$gene))
  tg <- unique(tg[nzchar(tg$mirna) & nzchar(tg$gene), c("mirna", "gene")])

  sig_mir <- mir[!is.na(mir$tier) & mir$tier <= 2, ]
  prot$prot_key <- toupper(prot$feature)
  frames <- list()
  fisher_rows <- list()
  for (i in seq_len(nrow(sig_mir))) {
    mi <- sig_mir$feature[i]
    genes <- unique(tg$gene[tg$mirna == mi])
    if (length(genes) == 0) next
    pm <- prot[prot$prot_key %in% genes, , drop = FALSE]
    if (nrow(pm) == 0) next
    mir_up <- sig_mir$log2FC[i] > 0
    inv_fun <- function(p) if (mir_up) (p$log2FC < 0 & p$primary_p < 0.05) else (p$log2FC > 0 & p$primary_p < 0.05)
    pm$inverse <- inv_fun(pm)
    frames[[length(frames) + 1]] <- data.frame(
      mirna = mi, mirna_log2FC = sig_mir$log2FC[i], mirna_tier = sig_mir$tier[i],
      gene = pm$prot_key, protein_log2FC = pm$log2FC, protein_p = pm$primary_p,
      protein_fdr = pm$fdr, protein_tier = pm$tier, inverse = pm$inverse,
      stringsAsFactors = FALSE)
    rest <- prot[!prot$prot_key %in% genes, , drop = FALSE]
    if (nrow(pm) >= 3 && nrow(rest) > 0) {
      a <- sum(pm$inverse); b <- nrow(pm) - a
      cc <- sum(inv_fun(rest)); dd <- nrow(rest) - cc
      ft <- fisher.test(matrix(c(a, b, cc, dd), nrow = 2), alternative = "greater")
      fisher_rows[[length(fisher_rows) + 1]] <- data.frame(
        mirna = mi, n_targets_measured = nrow(pm), n_inverse = a,
        n_other_measured = nrow(rest), n_other_inverse = cc, fisher_p = ft$p.value,
        stringsAsFactors = FALSE)
    }
  }
  if (length(frames)) {
    pairs <- do.call(rbind, frames)
    pairs <- pairs[order(!pairs$inverse, pairs$protein_p), ]
    inv <- pairs[pairs$inverse, ]
    for (mi in unique(inv$mirna)) {
      r <- inv[inv$mirna == mi, ]
      mir$inverse_targets[mir$feature == mi] <- paste(unique(r$gene), collapse = ";")
      mir$n_inverse_targets[mir$feature == mi] <- length(unique(r$gene))
    }
    for (g in unique(inv$gene)) {
      r <- inv[inv$gene == g, ]
      prot$inverse_mirnas[prot$prot_key == g] <- paste(unique(r$mirna), collapse = ";")
      prot$n_inverse_mirnas[prot$prot_key == g] <- length(unique(r$mirna))
    }
    write.table(pairs, file.path(outdir, "mirna_protein_pairs.tsv"), sep = "\t",
                quote = FALSE, row.names = FALSE)
  }
  if (length(fisher_rows)) {
    fisher_tab <- do.call(rbind, fisher_rows)
    fisher_tab$fisher_fdr <- p.adjust(fisher_tab$fisher_p, "BH")
    write.table(fisher_tab[order(fisher_tab$fisher_p), ], file.path(outdir, "mirna_target_enrichment.tsv"),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
} else {
  message("no target table given; skipping miRNA-protein pairing")
}

# ---------------------------------------------------------------- candidate list
pick <- function(x, omic, partner_col, n_col) {
  x <- x[!is.na(x$tier), ]
  if (nrow(x) == 0) return(NULL)
  data.frame(omic = omic, feature = x$feature, log2FC = x$log2FC, direction = x$direction,
             fdr = x$fdr, I2 = x$I2, n_studies = x$n_studies,
             direction_consistent = x$direction_consistent, loo_robust = x$loo_robust,
             second_method_agrees = x$second_method_agrees, fdr_second_method = x$fdr_second,
             tier = x$tier, cross_omics_partners = x[[partner_col]], n_cross_omics = x[[n_col]],
             stringsAsFactors = FALSE)
}
cand <- rbind(pick(mir, "miRNA", "inverse_targets", "n_inverse_targets"),
              pick(prot, "protein", "inverse_mirnas", "n_inverse_mirnas"))
if (is.null(cand)) {
  cand <- data.frame()
  message("no candidates reached tier 3")
} else {
  cand$final_rank_tier <- cand$tier - ifelse(cand$n_cross_omics > 0 & cand$tier > 1, 1, 0)
  cand <- cand[order(cand$final_rank_tier, cand$fdr), ]
}
write.table(cand, file.path(outdir, "candidates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# gene lists for pathway / enrichment tools (g:Profiler, clusterProfiler, ...)
sig_prot <- prot[!is.na(prot$tier) & prot$tier <= 2, ]
writeLines(unique(toupper(sig_prot$feature)), file.path(outdir, "protein_sig_genes.txt"))
if (exists("tg") && exists("sig_mir")) {
  tgenes <- unique(tg$gene[tg$mirna %in% sig_mir$feature])
  writeLines(tgenes, file.path(outdir, "mirna_target_genes.txt"))
} else {
  writeLines(character(0), file.path(outdir, "mirna_target_genes.txt"))
}

message("miRNA tiers: ", paste(names(table(mir$tier)), table(mir$tier), sep = "=", collapse = " "),
        " | protein tiers: ", paste(names(table(prot$tier)), table(prot$tier), sep = "=", collapse = " "))
message("results in ", outdir)
