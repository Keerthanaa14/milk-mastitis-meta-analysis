# Meta-analysis pipeline: per-study DE -> per-omic meta-analysis -> cross-omics candidates.
#
#   snakemake -n                         # dry run (check the DAG)
#   snakemake -c 8                       # run
#   snakemake -c 8 --configfile config/config.test.yaml    # run on the simulated test data
#
# One row per study in config/studies.tsv. Studies sharing the same omic and contrast
# are meta-analysed together.

import csv
import os

# The code (this Snakefile, scripts/, default config/) can live in one place (e.g. ~/meta_pipeline) while the run happens
# in another (e.g. /scratch/project_2021180/meta/meta_run): start it with
#   snakemake --snakefile ~/meta_pipeline/Snakefile --directory /scratch/.../meta_run --configfile config/config.yaml
# Relative paths in the config and in studies.tsv are resolved against the run directory.
SCRIPTS = os.path.join(workflow.basedir, "scripts")

configfile: os.path.join(workflow.basedir, "config", "config.yaml")   # defaults; --configfile overrides

STUDIES = []
STUDIES_FILE = config["studies"]
if not os.path.isabs(STUDIES_FILE) and not os.path.exists(STUDIES_FILE):
    STUDIES_FILE = os.path.join(workflow.basedir, STUDIES_FILE)
with open(STUDIES_FILE) as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        STUDIES.append({k: (v or "").strip() for k, v in row.items()})

# One row = one (study, contrast). A three-group study (healthy / subclinical / clinical) simply
# has one row per contrast, with the same study name. The DE job is called <study>__<contrast>.
for r in STUDIES:
    r["job"] = f"{r['study']}__{r['contrast']}"
BY_JOB = {r["job"]: r for r in STUDIES}
assert len(BY_JOB) == len(STUDIES), "each (study, contrast) pair in studies.tsv must be unique"

CONTRASTS = sorted({r["contrast"] for r in STUDIES})
OMICS = {c: sorted({r["omic"] for r in STUDIES if r["contrast"] == c}) for c in CONTRASTS}

# DE methods per omic. miRNA counts are analysed with BOTH edgeR and DESeq2 and each goes through
# its own meta-analysis; the first method in the list is the primary one, the other(s) must agree.
# Proteins (limma) have one method.
MIRNA_METHODS = config.get("mirna_methods", ["edger", "deseq2"])
assert MIRNA_METHODS and all(m in ("edger", "deseq2") for m in MIRNA_METHODS), \
    "mirna_methods must be a list drawn from: edger, deseq2"
# Other small-RNA classes (novel miRNAs, reference RNAs, tRNAs) are plain count matrices too: same two methods,
# own meta-analysis (omic = novel | reference | trna), not used in the miRNA-protein integration.
COUNT_OMICS = ["mirna", "novel", "reference", "trna"]
METHODS = {o: MIRNA_METHODS for o in COUNT_OMICS}
METHODS["protein"] = ["limma"]

wildcard_constraints:
    omic="mirna|novel|reference|trna|protein",
    method="edger|deseq2|limma",
    c="[A-Za-z0-9_-]+",
    study="[^/]+",
    name="[^/]+",
    job="[^/]+",

MAKE_QC = config.get("make_qc", True)
QC_TYPES = ("mirna_counts", "protein_lfq", "protein_matrix")
STUDY_ROWS = {}
for _r in STUDIES:
    STUDY_ROWS.setdefault(_r["study"], _r)


def studies_for(omic, contrast):
    return [r["study"] for r in STUDIES if r["omic"] == omic and r["contrast"] == contrast]


def meta_targets():
    out = []
    for c in CONTRASTS:
        for o in OMICS[c]:
            if len(studies_for(o, c)) >= config.get("min_studies", 2):
                out += [f"results/meta/{o}__{c}.{m}.tsv" for m in METHODS[o]]
    return out


# Which RNA contrast is integrated with which protein contrast. Default: same contrast label in both omics.
# Override in config.yaml, e.g. to compare subclinical RNA with all-mastitis protein:
#   integrations:
#     rna_subclinical__protein_mastitis: {mirna: subclinical_vs_healthy, protein: mastitis_vs_healthy}
INTEGRATIONS = {}
if config.get("integrations"):
    for _name, _p in config["integrations"].items():
        INTEGRATIONS[_name] = (_p["mirna"], _p["protein"])
else:
    for _c in CONTRASTS:
        if {"mirna", "protein"} <= set(OMICS[_c]):
            INTEGRATIONS[_c] = (_c, _c)
for _name, (_mc, _pc) in INTEGRATIONS.items():
    assert "mirna" in OMICS.get(_mc, []), f"integration {_name}: no miRNA studies for contrast {_mc}"
    assert "protein" in OMICS.get(_pc, []), f"integration {_name}: no protein studies for contrast {_pc}"


def compare_targets():
    return [t.replace("results/meta/", "results/meta_compare/").replace(".tsv", ".RE_vs_HK.tsv") for t in meta_targets()]


def cand_rna_pairs():
    return [(o, c) for c in CONTRASTS for o in OMICS[c]
            if o in COUNT_OMICS and len(studies_for(o, c)) >= config.get("min_studies", 2)]


def cand_protein_targets():
    return [f"results/candidates_protein/protein__{c}.candidates.tsv" for c in CONTRASTS
            if "protein" in OMICS[c] and len(studies_for("protein", c)) >= config.get("min_studies", 2)]


def cand_rna_targets():
    out = [f"results/candidates_rna/{o}__{c}.candidates.tsv" for o, c in cand_rna_pairs()]
    out += [f"results/candidates_rna/all_RNA__{c}.candidates.tsv" for c in sorted({c for _, c in cand_rna_pairs()})]
    return out


def integration_targets():
    return [f"results/integration/{n}/candidates.tsv" for n in INTEGRATIONS]


def qc_targets():
    if not MAKE_QC:
        return []
    out = [f"results/qc/{s}/sample_qc.pdf" for s, r in STUDY_ROWS.items() if r["de_type"] in QC_TYPES]
    out += [f"results/qc/{r['job']}/de_qc.pdf" for r in STUDIES]
    return out


rule all:
    input:
        meta_targets(),
        compare_targets(),
        cand_rna_targets(),
        cand_protein_targets(),
        integration_targets(),
        qc_targets(),


def de_inputs(w):
    r = BY_JOB[w.job]
    return [x for x in (r["matrix"], r["samples"]) if x]


def de_args(w):
    r = BY_JOB[w.job]
    opts = {
        "type": r["de_type"],
        "matrix": r["matrix"],
        "samples": r["samples"],
        "case": r["case"],
        "control": r["control"],
        "contrast": r["contrast"],
        "omic": r["omic"],
        "method": w.method,
        "plotdir": f"results/qc/{w.job}/model_{w.method}" if MAKE_QC else "",
        "min-valid": config.get("min_valid", ""),
        "normalize": config.get("protein_normalize", ""),
    }
    return " ".join(f"--{k} '{v}'" for k, v in opts.items() if str(v))


rule de_study:
    input:
        de_inputs,
    output:
        "results/de/{job}.{method}.tsv",
    params:
        sd=SCRIPTS,
        args=de_args,
        study=lambda w: BY_JOB[w.job]["study"],
    log:
        "logs/de_{job}.{method}.log",
    shell:
        "Rscript {params.sd}/de_study.R --study {params.study} {params.args} --out {output} &> {log}"


rule meta:
    input:
        lambda w: expand("results/de/{s}__{c}.{m}.tsv", s=studies_for(w.omic, w.c), c=w.c, m=w.method),
    output:
        tsv="results/meta/{omic}__{c}.{method}.tsv",
        forest="results/meta/{omic}__{c}.{method}_forest.pdf",
    params:
        sd=SCRIPTS,
        files=lambda w, input: ",".join(input),
        studies=lambda w: ",".join(studies_for(w.omic, w.c)),
        min_studies=config.get("min_studies", 2),
        primary=config.get("primary_model", "RE"),
        forest=config.get("forest_top", 20),
    log:
        "logs/meta_{omic}__{c}.{method}.log",
    shell:
        "Rscript {params.sd}/meta_analysis.R --files {params.files} --studies {params.studies} "
        "--omic {wildcards.omic} --min-studies {params.min_studies} --primary {params.primary} "
        "--forest {params.forest} --forest-pdf {output.forest} --out {output.tsv} &> {log}"


rule meta_compare:
    """RE vs Hartung-Knapp, side by side, for one meta-analysis."""
    input:
        "results/meta/{omic}__{c}.{method}.tsv",
    output:
        tsv="results/meta_compare/{omic}__{c}.{method}.RE_vs_HK.tsv",
        pdf="results/meta_compare/{omic}__{c}.{method}.RE_vs_HK.pdf",
    params:
        sd=SCRIPTS,
        fdr=config.get("fdr", 0.05),
    log:
        "logs/compare_{omic}__{c}.{method}.log",
    shell:
        "Rscript {params.sd}/compare_models.R --meta {input} --label {wildcards.omic}__{wildcards.c}.{wildcards.method} "
        "--fdr {params.fdr} --out-tsv {output.tsv} --out-pdf {output.pdf} &> {log}"


rule candidates_rna:
    """Tiered candidates for one RNA class (miRNA, novel, reference, tRNA) and contrast."""
    input:
        unpack(lambda w: dict(
            first=f"results/meta/{w.omic}__{w.c}.{MIRNA_METHODS[0]}.tsv",
            **({"second": f"results/meta/{w.omic}__{w.c}.{MIRNA_METHODS[1]}.tsv"} if len(MIRNA_METHODS) > 1 else {}))),
    output:
        "results/candidates_rna/{omic}__{c}.candidates.tsv",
    wildcard_constraints:
        omic="mirna|novel|reference|trna",
    params:
        sd=SCRIPTS,
        second=lambda w, input: (f"--second {input.second}" if len(MIRNA_METHODS) > 1 else ""),
        fdr=config.get("fdr", 0.05),
        lfc=config.get("min_log2fc", 0.58),
        i2=config.get("max_i2", 50),
        t1=config.get("tier1_min_studies", 3),
    log:
        "logs/candidates_rna_{omic}__{c}.log",
    shell:
        "Rscript {params.sd}/candidates_rna.R --first {input.first} {params.second} --class {wildcards.omic} "
        "--fdr {params.fdr} --min-log2fc {params.lfc} --max-i2 {params.i2} --tier1-min-studies {params.t1} "
        "--out {output} &> {log}"


rule candidates_rna_all:
    """All RNA classes of one contrast in one table."""
    input:
        lambda w: [f"results/candidates_rna/{o}__{w.c}.candidates.tsv" for o, c in cand_rna_pairs() if c == w.c],
    output:
        "results/candidates_rna/all_RNA__{c}.candidates.tsv",
    params:
        sd=SCRIPTS,
        files=lambda w, input: ",".join(input),
    log:
        "logs/candidates_rna_all__{c}.log",
    shell:
        "Rscript {params.sd}/combine_candidates.R --files {params.files} --out {output} &> {log}"


rule candidates_protein:
    """Tiered protein candidates for one contrast (same tiers as RNA, limma only, no pairing with miRNA)."""
    input:
        "results/meta/protein__{c}.limma.tsv",
    output:
        "results/candidates_protein/protein__{c}.candidates.tsv",
    params:
        sd=SCRIPTS,
        fdr=config.get("fdr", 0.05),
        lfc=config.get("min_log2fc", 0.58),
        i2=config.get("max_i2", 50),
        t1=config.get("tier1_min_studies", 3),
    log:
        "logs/candidates_protein_{c}.log",
    shell:
        "Rscript {params.sd}/candidates_rna.R --first {input} --class protein "
        "--fdr {params.fdr} --min-log2fc {params.lfc} --max-i2 {params.i2} --tier1-min-studies {params.t1} "
        "--out {output} &> {log}"


def integrate_inputs(w):
    mc, pc = INTEGRATIONS[w.name]
    d = {
        "mirna": f"results/meta/mirna__{mc}.{MIRNA_METHODS[0]}.tsv",
        "protein": f"results/meta/protein__{pc}.limma.tsv",
    }
    if len(MIRNA_METHODS) > 1:
        d["mirna_second"] = f"results/meta/mirna__{mc}.{MIRNA_METHODS[1]}.tsv"
    return d


rule integrate:
    input:
        unpack(integrate_inputs),
    output:
        cand="results/integration/{name}/candidates.tsv",
        mirna_genes="results/integration/{name}/mirna_target_genes.txt",
        protein_genes="results/integration/{name}/protein_sig_genes.txt",
    params:
        sd=SCRIPTS,
        outdir="results/integration/{name}",
        targets=(f"--targets '{config['targets']}'" if config.get("targets") else ""),
        second=lambda w, input: (f"--mirna-second {input.mirna_second}" if len(MIRNA_METHODS) > 1 else ""),
        fdr=config.get("fdr", 0.05),
        lfc=config.get("min_log2fc", 0.58),
        i2=config.get("max_i2", 50),
        t1=config.get("tier1_min_studies", 3),
    log:
        "logs/integrate_{name}.log",
    shell:
        "Rscript {params.sd}/integrate_omics.R --mirna {input.mirna} {params.second} --protein {input.protein} "
        "{params.targets} --fdr {params.fdr} --min-log2fc {params.lfc} --max-i2 {params.i2} "
        "--tier1-min-studies {params.t1} --outdir {params.outdir} &> {log}"


# ---------------------------------------------------------------- QC plots
rule qc_study:
    """Sample-level QC of one study (library sizes, missingness, PCA, heatmaps, ...)."""
    input:
        lambda w: [x for x in (STUDY_ROWS[w.study]["matrix"], STUDY_ROWS[w.study]["samples"]) if x],
    output:
        pdf="results/qc/{study}/sample_qc.pdf",
        tsv="results/qc/{study}/sample_qc_summary.tsv",
    params:
        sd=SCRIPTS,
        type=lambda w: STUDY_ROWS[w.study]["de_type"],
        matrix=lambda w: STUDY_ROWS[w.study]["matrix"],
        samples=lambda w: STUDY_ROWS[w.study]["samples"],
        deseq2="yes" if "deseq2" in MIRNA_METHODS else "no",
        outdir="results/qc/{study}",
    log:
        "logs/qc_{study}.log",
    shell:
        "Rscript {params.sd}/qc_study.R --study {wildcards.study} --type {params.type} --matrix {params.matrix} "
        "--samples {params.samples} --deseq2 {params.deseq2} --outdir {params.outdir} &> {log}"


rule qc_de:
    """Volcano, p-value histogram, top-20 and (miRNA) edgeR-vs-DESeq2 comparison for one study and contrast."""
    input:
        lambda w: expand("results/de/{j}.{m}.tsv", j=w.job, m=METHODS[BY_JOB[w.job]["omic"]]),
    output:
        "results/qc/{job}/de_qc.pdf",
    params:
        sd=SCRIPTS,
        files=lambda w, input: ",".join(input),
        methods=lambda w: ",".join(METHODS[BY_JOB[w.job]["omic"]]),
    log:
        "logs/qcde_{job}.log",
    shell:
        "Rscript {params.sd}/qc_de.R --files {params.files} --methods {params.methods} "
        "--label {wildcards.job} --out {output} &> {log}"
