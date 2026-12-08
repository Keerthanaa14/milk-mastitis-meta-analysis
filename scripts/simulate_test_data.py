#!/usr/bin/env python3
"""Simulate a small test dataset with KNOWN true differential features, in the exact
input formats the pipeline expects, so you can check that the pipeline runs and finds them.

Writes (under the pipeline folder):
  tests/data/mirna_{A,B,C}/counts.tsv + samples.tsv         raw miRNA counts
  tests/data/prot_{A,B,C}/matrix.tsv  + samples.tsv         protein intensities (protein_matrix type)
  tests/data/targets.tsv                                    miRNA -> gene targets (some planted)
  tests/truth.tsv                                           which features are truly up/down
  config/studies.test.tsv, config/config.test.yaml

Run it from the run directory (it writes tests/ and config/*.test.* there), then:
  snakemake --snakefile <pipeline>/Snakefile --directory . -c 4 --configfile config/config.test.yaml
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy import stats

pipeline_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
root = os.getcwd()          # test data and test configs are written under the run directory
os.makedirs(os.path.join(root, "config"), exist_ok=True)
rng = np.random.default_rng(42)

N_MIR, N_PROT = 250, 600
mir_ids = [f"bta-miR-{i}-5p" for i in range(1, N_MIR + 1)]
genes = [f"GENE{i:04d}" for i in range(1, N_PROT + 1)]
prot_ids = [f"P{i:05d}" for i in range(1, N_PROT + 1)]

# ---------------------------------------------------------------- truth
true_mir = rng.choice(N_MIR, 15, replace=False)
mir_dir = np.zeros(N_MIR)
mir_dir[true_mir[:8]] = 1.2
mir_dir[true_mir[8:]] = -1.2
true_prot = rng.choice(N_PROT, 30, replace=False)
prot_dir = np.zeros(N_PROT)
prot_dir[true_prot[:15]] = 0.9
prot_dir[true_prot[15:]] = -0.9

truth = pd.concat([
    pd.DataFrame({"omic": "mirna", "feature": [mir_ids[i] for i in true_mir],
                  "true_log2FC": mir_dir[true_mir]}),
    pd.DataFrame({"omic": "protein", "feature": [genes[i] for i in true_prot],
                  "true_log2FC": prot_dir[true_prot]}),
])


def write_sheet(path, ids, groups, batch=None):
    df = pd.DataFrame({"sample": ids, "group": groups})
    if batch is not None:
        df["batch"] = batch
    df.to_csv(path, sep="\t", index=False)


# ---------------------------------------------------------------- miRNA counts
base_mu = np.exp(rng.normal(4.0, 2.0, N_MIR))
mir_studies = {"A": 6, "B": 8, "C": 5}
for name, n in mir_studies.items():
    d = os.path.join(root, "tests", "data", f"mirna_{name}")
    os.makedirs(d, exist_ok=True)
    study_eff = mir_dir + np.where(mir_dir != 0, rng.normal(0, 0.2, N_MIR), 0)
    ids, groups, cols = [], [], []
    for g in ("healthy", "mastitis"):
        for j in range(n):
            sid = f"{name}_{g[:1].upper()}{j + 1}"
            lib = np.exp(rng.normal(0, 0.3))
            mu = base_mu * lib * (2 ** (study_eff if g == "mastitis" else 0))
            size = 1 / 0.1
            counts = rng.negative_binomial(size, size / (size + mu))
            ids.append(sid)
            groups.append(g)
            cols.append(counts)
    mat = pd.DataFrame(np.column_stack(cols), index=mir_ids, columns=ids)
    mat.index.name = "feature_id"
    mat.to_csv(os.path.join(d, "counts.tsv"), sep="\t")
    batch = None
    if name == "B":  # exercise the batch code path (balanced across groups)
        batch = [f"b{(j % 2) + 1}" for g in range(2) for j in range(n)]
    write_sheet(os.path.join(d, "samples.tsv"), ids, groups, batch)

# ---------------------------------------------------------------- protein intensities
base_int = rng.normal(25, 2.5, N_PROT)
prot_studies = {"A": 5, "B": 6, "C": 4}
for name, n in prot_studies.items():
    d = os.path.join(root, "tests", "data", f"prot_{name}")
    os.makedirs(d, exist_ok=True)
    study_eff = prot_dir + np.where(prot_dir != 0, rng.normal(0, 0.15, N_PROT), 0)
    ids, groups, cols = [], [], []
    for g in ("healthy", "mastitis"):
        for j in range(n):
            sid = f"{name}_{g[:1].upper()}{j + 1}"
            x = base_int + rng.normal(0, 0.3) + rng.normal(0, 0.4, N_PROT)
            if g == "mastitis":
                x = x + study_eff
            inten = 2.0 ** x
            inten[rng.random(N_PROT) < 0.08] = 0.0  # missing values written as 0, like MaxQuant
            ids.append(sid)
            groups.append(g)
            cols.append(inten)
    mat = pd.DataFrame(np.column_stack(cols), columns=ids)
    mat.insert(0, "gene_symbol", genes)
    mat.insert(0, "feature_id", prot_ids)
    mat.to_csv(os.path.join(d, "matrix.tsv"), sep="\t", index=False)
    write_sheet(os.path.join(d, "samples.tsv"), ids, groups)

# ---------------------------------------------------------------- miRNA targets
rows = []
up_mirs = [mir_ids[i] for i in true_mir[:8]]
down_genes = [genes[i] for i in true_prot[15:]]
for m in up_mirs[:5]:  # planted: up miRNA -> down proteins
    for g in rng.choice(down_genes, 3, replace=False):
        rows.append((m, g))
for m in rng.choice(mir_ids, 40, replace=False):  # background noise pairs
    for g in rng.choice(genes, 10, replace=False):
        rows.append((m, g))
targets = pd.DataFrame(rows, columns=["mirna", "gene"]).drop_duplicates()
targets.to_csv(os.path.join(root, "tests", "data", "targets.tsv"), sep="\t", index=False)
truth.to_csv(os.path.join(root, "tests", "truth.tsv"), sep="\t", index=False)

# ---------------------------------------------------------------- config for the test
studies = []
for n in mir_studies:
    studies.append((f"mirna_{n}", "mirna", "mirna_counts", f"tests/data/mirna_{n}/counts.tsv",
                    f"tests/data/mirna_{n}/samples.tsv", "mastitis", "healthy", "mastitis_vs_healthy"))
for n in prot_studies:
    studies.append((f"prot_{n}", "protein", "protein_matrix", f"tests/data/prot_{n}/matrix.tsv",
                    f"tests/data/prot_{n}/samples.tsv", "mastitis", "healthy", "mastitis_vs_healthy"))
pd.DataFrame(studies, columns=["study", "omic", "de_type", "matrix", "samples", "case", "control",
                               "contrast"]).to_csv(os.path.join(root, "config", "studies.test.tsv"),
                                                   sep="\t", index=False)
with open(os.path.join(pipeline_root, "config", "config.yaml")) as fh:
    cfg = fh.read()
cfg = cfg.replace("studies: config/studies.tsv", "studies: config/studies.test.tsv")
cfg = cfg.replace('targets: ""', 'targets: "tests/data/targets.tsv"')
with open(os.path.join(root, "config", "config.test.yaml"), "w") as fh:
    fh.write(cfg)

# ---------------------------------------------------------------- sanity check of the data itself
# (independent of the pipeline: per-study shrunken t-statistic, then fixed-effect combination)


def welch(a, b):
    """Difference of means with an empirically shrunken variance (what limma/edgeR do),
    because plain per-feature variances are unreliable with 4-8 samples per group."""
    na, nb = (~np.isnan(a)).sum(1), (~np.isnan(b)).sum(1)
    ok = (na >= 2) & (nb >= 2)
    va, vb = np.nanvar(a, 1, ddof=1), np.nanvar(b, 1, ddof=1)
    df = na + nb - 2
    pooled = ((na - 1) * va + (nb - 1) * vb) / np.where(df > 0, df, 1)
    s0 = np.nanmedian(pooled[ok])
    mod = (4 * s0 + df * pooled) / (4 + df)
    e = np.nanmean(b, 1) - np.nanmean(a, 1)
    se = np.sqrt(mod * (1 / na + 1 / nb))
    e[~ok], se[~ok] = np.nan, np.nan
    return e, se


def fe_recovery(effs, ses, truth_idx, label):
    effs, ses = np.array(effs), np.array(ses)
    w = 1 / ses ** 2
    est = np.nansum(w * effs, 0) / np.nansum(w, 0)
    z = est * np.sqrt(np.nansum(w, 0))
    p = 2 * stats.norm.sf(np.abs(z))
    ok = ~np.isnan(p)
    q = np.full_like(p, 1.0)
    q[ok] = stats.false_discovery_control(p[ok])
    hit = q < 0.05
    print(f"{label}: {hit[truth_idx].sum()}/{len(truth_idx)} true features found, "
          f"{hit.sum() - hit[truth_idx].sum()} false positives at FDR 5% (fixed-effect check)")


effs, ses = [], []
for name, n in mir_studies.items():
    m = pd.read_csv(os.path.join(root, "tests/data", f"mirna_{name}", "counts.tsv"), sep="\t", index_col=0)
    lib = m.sum(axis=0)
    lg = np.log2(m.div(lib / lib.mean(), axis=1) + 1).values
    e, s = welch(lg[:, :n], lg[:, n:])
    effs.append(e)
    ses.append(s)
fe_recovery(effs, ses, true_mir, "miRNA")

effs, ses = [], []
for name, n in prot_studies.items():
    m = pd.read_csv(os.path.join(root, "tests/data", f"prot_{name}", "matrix.tsv"), sep="\t")
    x = m.iloc[:, 2:].values.astype(float)
    x[x <= 0] = np.nan
    lg = np.log2(x)
    lg = lg - np.nanmedian(lg, 0)
    e, s = welch(lg[:, :n], lg[:, n:])
    effs.append(e)
    ses.append(s)
fe_recovery(effs, ses, true_prot, "protein")
print("planted miRNA->protein pairs:", 5 * 3)
print("test data written under", os.path.join(root, "tests"))
