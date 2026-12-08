#!/usr/bin/env python3
"""Turn a MaxQuant TMT proteinGroups.txt into a protein_matrix for the pipeline (standard library only).

For every plex the internal-standard (IS) channel is the denominator: ratio = corrected reporter
intensity of the sample channel / IS channel. Output is on the LINEAR scale (the pipeline logs it);
missing (0 in sample or IS) -> empty. Reverse / contaminant / site-only groups are removed.
Gene symbol is taken from GN= in the first Fasta header.

Sample sheet needs: sample, plex, channel (127..131 = reporter 2..6; 126 = reporter 1 = IS).
The plex name (six1) is turned into the MaxQuant experiment name with --experiment-pattern ({n} = trailing number).

  prep_tmt.py --protein-groups proteinGroups.txt --samples samples.tsv --out milk_ratio_matrix.tsv \
      [--experiment-pattern 20190529_milk_sixplex{n}]
"""
import argparse, csv, re, sys

ap = argparse.ArgumentParser()
ap.add_argument("--protein-groups", required=True)
ap.add_argument("--samples", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--experiment-pattern", default="20190529_milk_sixplex{n}")
ap.add_argument("--is-channel", default="126")
a = ap.parse_args()

CH = {"126": 1, "127": 2, "128": 3, "129": 4, "130": 5, "131": 6}
csv.field_size_limit(sys.maxsize)
with open(a.protein_groups, newline="") as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    rows = list(rdr)
    cols = rdr.fieldnames
n0 = len(rows)
for col in ("Reverse", "Potential contaminant", "Only identified by site"):
    if col in cols:
        rows = [r for r in rows if r[col] != "+"]
print(f"{n0} protein groups, {len(rows)} after removing reverse/contaminant/site-only", file=sys.stderr)

with open(a.samples, newline="") as fh:
    ss = list(csv.DictReader(fh, delimiter="\t"))

def num(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return 0.0
    return v if v == v else 0.0

spec = []
for s in ss:
    exp = a.experiment_pattern.format(n=re.search(r"(\d+)$", s["plex"]).group(1))
    c_s = f"Reporter intensity corrected {CH[s['channel']]} {exp}"
    c_i = f"Reporter intensity corrected {CH[a.is_channel]} {exp}"
    for c in (c_s, c_i):
        if c not in cols:
            sys.exit(f"missing column: {c}")
    spec.append((s["sample"], c_s, c_i))

def gene(h):
    m = re.search(r" GN=([^ ;]+)", (h or "").split(";")[0])
    return m.group(1) if m else ""

seen, out_rows = set(), []
valid = {s: 0 for s, _, _ in spec}
for r in rows:
    fid = r["Protein IDs"].split(";")[0]
    if fid in seen:
        continue
    seen.add(fid)
    vals = []
    for s, c_s, c_i in spec:
        n, d = num(r[c_s]), num(r[c_i])
        if n > 0 and d > 0:
            vals.append(repr(n / d)); valid[s] += 1
        else:
            vals.append("")
    out_rows.append([fid, gene(r.get("Fasta headers", ""))] + vals)

with open(a.out, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(["feature_id", "gene_symbol"] + [s for s, _, _ in spec])
    w.writerows(out_rows)
print(f"wrote {a.out}: {len(out_rows)} proteins x {len(spec)} samples; valid values per sample: {valid}", file=sys.stderr)
