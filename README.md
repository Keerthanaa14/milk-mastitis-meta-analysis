# Mastitis biomarker meta-analysis pipeline (miRNA + protein)

Snakemake workflow: per-study DE (R) -> per-omic meta-analysis (R, metafor) -> cross-omics candidate list.

## Setup
    conda env create -f environment.yml && conda activate mastitis-meta
(or load R with limma, edgeR, metafor and Snakemake from your cluster modules)

## 1. Describe your studies: config/studies.tsv (one row per study, tab-separated)
| column   | meaning |
|----------|---------|
| study    | unique name, e.g. PXD012289_protein |
| omic     | `mirna` or `protein` |
| de_type  | `mirna_counts`, `protein_lfq`, `protein_matrix`, or `precomputed` |
| matrix   | counts matrix / MaxQuant proteinGroups.txt / intensity matrix / DE table |
| samples  | sample sheet (columns: sample, group, optional batch); empty for `precomputed` |
| case     | group label(s) of cases; pool several with commas, e.g. subclinical,clinical |
| control  | group label(s) of controls |
| contrast | label for the comparison; studies with the same omic AND contrast are meta-analysed together |

Input formats
- mirna_counts: raw counts, first column = miRNA id (e.g. bta-miR-21-5p), one column per sample. Never normalised counts.
- protein_lfq: MaxQuant proteinGroups.txt; sample sheet `sample` values must equal the text after "LFQ intensity ".
- protein_matrix: first column feature_id, optional column gene_symbol, then one column per sample (raw intensities; 0/NA = missing). Use for TMT, DIA, etc.
- precomputed: a table with feature_id, log2FC, SE (optional: gene_symbol, pvalue, n_case, n_control).
- Keep contrasts like-for-like: do not mix subclinical and clinical in one contrast unless you intend to.
- Three-group studies (healthy / subclinical / clinical): give the study ONE row per contrast, same study name, e.g.
  `miRNA_C ... subclinical healthy subclinical_vs_healthy` and `miRNA_C ... clinical healthy clinical_vs_healthy`
  (optionally `clinical subclinical clinical_vs_subclinical`). The model is fitted once per row on all groups in the
  sample sheet (~0 + group, as in the lab's edgeR protocol); only the tested contrast differs. A two-group study
  that only has "mastitis" can join a `clinical_vs_healthy` or a pooled contrast, so decide the label deliberately.

## 2. Options: config/config.yaml (primary_model, FDR, thresholds, optional miRNA target table)
Target table (optional): tab-separated, columns `mirna`, `gene` (from TargetScan / miRDB / miRTarBase for cow, or human orthologues).

## 3. Run
    snakemake -n                      # dry run
    snakemake -c 8
Test on simulated data first:
    python3 scripts/simulate_test_data.py
    snakemake -c 4 --configfile config/config.test.yaml
The simulated data contain 15 true miRNAs and 30 true proteins (tests/truth.tsv): you should find
most of them as Tier 1 or Tier 2 candidates.

## Outputs
- results/de/<study>__<contrast>.<method>.tsv  (method = edger, deseq2 or limma)                   standardised per-study DE
- results/meta/<omic>__<contrast>.<method>.tsv      meta-analysis (+ _forest.pdf)
- results/integration/<contrast>/candidates.tsv   ranked biomarker candidates (tier 1 best)
- results/integration/<contrast>/mirna_protein_pairs.tsv, mirna_target_enrichment.tsv
- results/integration/<contrast>/protein_sig_genes.txt, mirna_target_genes.txt   (for pathway enrichment)

Key meta columns: log2FC (pooled), fdr, I2 (heterogeneity %), direction_consistent, loo_robust
(leave-one-study-out), n_studies, per-study log2FC__<study>.

## Using the lab's small-RNA pipeline output (e.g. GSE201588)
- matrix  = mirbase_mature_species_star-counts.tsv
- samples = sampleInfo.tsv (sampleID, group, DEgroup). de_study.R reads `sampleID` and uses a `condition` column if present, otherwise `DEgroup`
  (override with `--group-col`). Numeric labels such as 1/2/3 work: put the numbers in the `case` and
  `control` columns of studies.tsv, but record what they mean (e.g. 1 = healthy) in your notes.

## Two DE methods for miRNA (edgeR + DESeq2)
`mirna_methods: [edger, deseq2]` in config.yaml (first = primary). For every miRNA study and contrast both methods are run
on the SAME filtered feature set (filterByExpr, min.count 10, min.total.count 15). Each method then goes through its own
meta-analysis (results/meta/mirna__<contrast>.edger.tsv and .deseq2.tsv). At the integration step a miRNA keeps tier 1 or 2
only if the DESeq2 meta-analysis also has FDR < `fdr` with the same direction; otherwise it is demoted to tier 3 and
`second_method_agrees` = FALSE in candidates.tsv. Overlap is applied to the pooled results, never to the per-study tables,
so no estimates are thrown away before pooling. Proteins use limma only. Set `mirna_methods: [edger]` to skip DESeq2.

## QC plots (results/qc/)
- `results/qc/<study>/sample_qc.pdf` + `sample_qc_summary.tsv` (one per study, raw data):
  - miRNA: library sizes, alignment rate (if sampleInfo has an `AlignmentRate` column), read dominance (top miRNAs, cumulative
    reads), sparsity, raw count distribution, TMM factors, logCPM boxplots, PCA + scree, t-SNE, dendrogram, sample
    correlation heatmap, top-50 variable miRNA heatmap, DESeq2 rlog PCA (when DESeq2 is in mirna_methods).
  - proteins: proteins quantified per sample/group, % missing, detection-rate histogram, missingness map, intensities before and
    after median normalisation, intensity density, dynamic range and top-protein dominance, within-group CV, PCA + scree,
    dendrogram, correlation heatmap, top-50 variable protein heatmap. `top20_proteins.tsv` lists the most abundant proteins.
- `results/qc/<study>__<contrast>/de_qc.pdf`: volcano, p-value histogram and top-20 bars for each method; for miRNA also
  edgeR-vs-DESeq2 log2FC and p-value scatter, Bland-Altman and an agreement bar (numbers in `de_qc_method_agreement.tsv`).
- `results/qc/<study>__<contrast>/model_<method>/`: edgeR BCV + MD plots, DESeq2 dispersion + MA plots (PNG).
- Set `make_qc: false` in config.yaml to skip all of them.

## Running on Roihu (code in home, run in scratch)
- Code: `~/meta_pipeline` (unpack the tarball in your home directory).
- Run directory: `/scratch/project_2021180/meta/meta_run` (created by the run script): `config/config.yaml` + `config/studies.tsv`
  (your editable copies), `data/`, `results/`, `logs/`. Relative paths in studies.tsv are relative to this folder; absolute paths are fine.
1. Once: `sbatch ~/meta_pipeline/roihu/setup_roihu.sh` (R packages and Snakemake go to /scratch/project_2021180, not home;
   set `R_MODULE=` if the R module is not called r-env, see `module spider R`).
2. `mkdir -p /scratch/project_2021180/meta/meta_run && cd /scratch/project_2021180/meta/meta_run`
3. Test: `sbatch --export=ALL,TEST=1 ~/meta_pipeline/roihu/run_pipeline_roihu.sh`
4. Real data: `sbatch ~/meta_pipeline/roihu/run_pipeline_roihu.sh` the first time creates `config/studies.tsv` from the template and
   stops; edit it, put the sample sheets and counts under `data/`, check with `sbatch --export=ALL,DRYRUN=1 ...`, then run
   without DRYRUN. Slurm logs: `meta_pipe_<jobid>.out` in the folder you submitted from.

## Pairing different contrasts across omics
By default the miRNA and protein meta-analyses are integrated when they share a contrast label. To integrate, e.g., subclinical
miRNA results with mastitis (all severities) protein results, add `integrations:` to config.yaml (see the example there). Results go
to `results/integration/<name>/`. Read such results with care: the protein signature covers mixed severities, so only
the direction of change and the cross-omics support are comparable, not effect sizes.

## Repeated samples and animals (e.g. GSE149856: 3 sampling days per cow and quarter)
Optional sample-sheet columns for miRNA studies:
- `batch`: animal (or any batch). It is added to the model if the requested contrast can still be estimated, so a High-vs-Low
  comparison within the same cows is a paired analysis. If the contrast cannot be separated from batch (e.g. healthy animals
  compared with infected animals while animal is in the model) the pipeline logs that and fits without batch.
- `unit`: samples sharing a unit (same animal and quarter measured on several days) have their raw counts summed into one
  pseudo-sample, so repeats are not counted as independent replicates. They must share group and batch.
See sample_sheets/GSE149856_samples.tsv for an example.

## TMT studies (e.g. PXD022595)

`scripts/prep_tmt.py` turns a MaxQuant TMT `proteinGroups.txt` into a `protein_matrix` input:
each sample channel is divided by its plex's internal-standard channel (linear ratio; the pipeline
logs it). The sample sheet needs `sample, group, plex, channel`. Example:

    python3 $PIPE/scripts/prep_tmt.py --protein-groups <txt>/proteinGroups.txt \
        --samples data/PXD022595/samples.tsv --out data/PXD022595/milk_log2ratio_matrix.tsv \
        --experiment-pattern 20190529_milk_sixplex{n}

Proteins are often quantified in only some plexes, so missing values come in plex-sized blocks; the
sample sheet therefore has no `batch` column (the internal-standard ratio already removes the plex scale).

## Other small-RNA classes (novel, reference, tRNA)

Each class (`novel_counts.tsv`, `reference_counts.tsv`, `trna_counts.tsv`) is analysed like the miRNA counts
(edgeR + DESeq2, same sample sheet) as its own omic: add rows with `omic` = `novel`, `reference` or `trna`,
`de_type` = `mirna_counts`, and a unique study name such as `GSE201588_trna`. Each class is meta-analysed on its
own (`results/meta/trna__<contrast>.*.tsv`); only `mirna` is integrated with protein.
Novel features are named per study, so they only meta-analyse if the IDs are shared across studies.

## RE vs Hartung-Knapp side by side

Every meta table has `p_RE`, `fdr_RE`, `p_HK`, `fdr_HK`; `primary_model` only decides which one drives `fdr`, the
candidate tiers and the integration. `results/meta_compare/<omic>__<contrast>.<method>.RE_vs_HK.{tsv,pdf}` lists each
feature as `both`, `RE only`, `HK only` or `neither` at the configured FDR, with a -log10 p scatter and a count bar chart.

## Candidate lists per RNA class

`results/candidates_rna/<class>__<contrast>.candidates.tsv` (class = mirna, novel, reference, trna) applies the same tier
rules as the integration step, including the DESeq2 confirmation, without needing proteins or targets.
`results/candidates_rna/all_RNA__<contrast>.candidates.tsv` stacks the classes of a contrast, sorted by tier and FDR.


## Which proteins were dropped (missing-value filter)

For every protein study and contrast, `results/qc/<study>__<contrast>/model_limma/` holds
`proteins_dropped.tsv` (each dropped protein, valid values per group, and the reason: absent in all cases,
absent in all controls, no values, or too few valid values) and `proteins_dropped.pdf` (% valid values in
controls vs cases for every protein, dropped ones coloured). Proteins absent in one group cannot be tested
by limma but may be on/off markers, so look at that table by hand.
