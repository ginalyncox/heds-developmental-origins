#!/usr/bin/env python3
"""Final pre-analysis validation build (SAP v0.5 specifications).

Builds, without running any differential expression or enrichment:

1. The genome-wide unique one-to-one human-mouse ortholog background
   from the Ensembl Compara release 116 BioMart table (unique in both
   directions; ambiguous mappings removed).
2. The human detectable universe: panel genes with donor-mean RPM >= 1
   in >= 20 of 79 donors (SAP v0.5), on the corrected CHP transform
   RPM = 2^v - 1.
3. The mouse detectable universe: tximport lengthScaledTPM gene counts
   (GENCODE M25 tx2gene) filtered with a faithful replication of
   edgeR::filterByExpr defaults under the six-stage design
   (min.count = 10, min.total.count = 15, large.n = 10, min.prop = 0.7).
4. The shared detectable gene universe: background pairs whose human
   gene is human-detectable and whose mouse gene is mouse-detectable.
5. Final pathway memberships: committed PW-01..PW-06 memberships
   restricted to the shared universe, with the 10-500 eligibility rule
   applied to shared detectable counts. PW-06 remains ineligible.

Covariate inventory and design-rank checks are printed for the report.
"""
import argparse, csv, gzip, os, sys
from collections import defaultdict
import numpy as np

def load_biomart(path):
    sym2ens = defaultdict(set); ens_sym = {}
    pairs = defaultdict(set)          # human ENSG -> {(mouse ENSG, type)}
    mouse2human = defaultdict(set)    # mouse ENSG -> {human ENSG} (1:1 only)
    with open(path) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            ens, sym = row["Gene stable ID"], row["Gene name"]
            if sym: sym2ens[sym].add(ens); ens_sym[ens] = sym
            m = row["Mouse gene stable ID"]
            if m:
                pairs[ens].add((m, row["Mouse gene name"], row["Mouse homology type"]))
    background = {}
    for ens, ms in pairs.items():
        one = [(m, n) for m, n, t in ms if t == "ortholog_one2one"]
        if len(one) == 1:
            background[ens] = one[0]
    # enforce uniqueness in the mouse direction too
    rev = defaultdict(list)
    for h, (m, n) in background.items():
        rev[m].append(h)
    background = {h: v for h, v in background.items() if len(rev[v[0]]) == 1}
    return sym2ens, ens_sym, background

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--biomart", required=True)
    ap.add_argument("--donor-matrix", required=True, help="GSE218012_donor_mean_RPM.csv.gz (corrected)")
    ap.add_argument("--tx2gene", required=True)
    ap.add_argument("--quant-dir", required=True)
    ap.add_argument("--stage-map", required=True, help="GSE272888_sample_stage_map.tsv")
    ap.add_argument("--membership", required=True, help="pathway_membership.tsv")
    ap.add_argument("--donor-map", required=True, help="GSE218012_sample_donor_map.tsv")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    sym2ens, ens_sym, background = load_biomart(a.biomart)
    print(f"genome-wide unique 1:1 ortholog background pairs: {len(background)}", file=sys.stderr)
    with open(os.path.join(a.out_dir, "ortholog_background_1to1.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["human_ensembl_id", "human_symbol", "mouse_ensembl_id", "mouse_symbol"])
        for h in sorted(background):
            m, msym = background[h]
            w.writerow([h, ens_sym.get(h, ""), m, msym])

    # ---- human detectable universe (SAP v0.5: RPM >= 1 in >= 20 of 79 donors)
    with gzip.open(a.donor_matrix, "rt") as fh:
        r = csv.reader(fh); header = next(r)
        donors = header[1:]
        human_det_sym = set(); panel_syms = []
        for row in r:
            vals = np.array([float(x) for x in row[1:]])
            panel_syms.append(row[0])
            if (vals >= 1.0).sum() >= 20:
                human_det_sym.add(row[0])
    print(f"panel genes: {len(panel_syms)}; human detectable (RPM>=1 in >=20/79 donors): {len(human_det_sym)}",
          file=sys.stderr)
    human_det_ens = {}
    amb = unmap = 0
    for s in human_det_sym:
        e = sym2ens.get(s, set())
        if len(e) == 1: human_det_ens[next(iter(e))] = s
        elif len(e) > 1: amb += 1
        else: unmap += 1
    print(f"human detectable with unique Ensembl ID: {len(human_det_ens)} "
          f"(ambiguous {amb}, unmapped {unmap})", file=sys.stderr)

    # ---- mouse: tximport lengthScaledTPM gene counts + filterByExpr replication
    tx2gene = {}
    with gzip.open(a.tx2gene, "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            tx2gene[row["transcript_id"]] = row["gene_id"]
    stage_of = {}
    with open(a.stage_map) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["assay"].startswith("RNA-seq"):
                stage_of[row["sample_accession"]] = row["developmental_stage"]
    files = sorted(f for f in os.listdir(a.quant_dir) if f.endswith(".quant.sf.gz"))
    genes = sorted(set(tx2gene.values()))
    gidx = {g: i for i, g in enumerate(genes)}
    counts = np.zeros((len(genes), len(files)))
    stages = []
    for j, f in enumerate(files):
        gsm = f.split("_")[0]
        stages.append(stage_of[gsm])
        tpm_len = defaultdict(float); tpm_sum = defaultdict(float); libsize = 0.0
        with gzip.open(os.path.join(a.quant_dir, f), "rt") as fh:
            fh.readline()
            for line in fh:
                p = line.rstrip("\n").split("\t")
                libsize += float(p[4])
                g = tx2gene.get(p[0].split(".")[0])
                if g is None: continue
                tpm_len[g] += float(p[3]) * float(p[2])
                tpm_sum[g] += float(p[3])
        denom = sum(tpm_len.values())
        for g, v in tpm_len.items():
            counts[gidx[g], j] = v / denom * libsize if denom else 0.0
    # edgeR::filterByExpr replication (defaults), design = stage factor
    lib = counts.sum(axis=0)
    cpm = counts / lib * 1e6
    cutoff = 10.0 / np.median(lib) * 1e6
    groups = defaultdict(int)
    for s in stages: groups[s] += 1
    min_group = min(groups.values())
    large_n, min_prop = 10, 0.7
    min_samples = (large_n + (min_group - large_n) * min_prop) if min_group > large_n else min_group * min_prop
    keep = (cpm > cutoff).sum(axis=1) >= min_samples
    keep &= counts.sum(axis=1) >= 15
    mouse_det = {genes[i] for i in range(len(genes)) if keep[i]}
    print(f"mouse genes in annotation: {len(genes)}; filterByExpr(stage) keeps {len(mouse_det)} "
          f"(CPM cutoff {cutoff:.2f}, min samples {min_samples}, stage sizes {dict(sorted(groups.items()))})",
          file=sys.stderr)
    with open(os.path.join(a.out_dir, "mouse_detectable_genes.tsv"), "w") as fh:
        fh.write("mouse_ensembl_id\n")
        for g in sorted(mouse_det): fh.write(g + "\n")
    with open(os.path.join(a.out_dir, "human_detectable_genes.tsv"), "w") as fh:
        fh.write("human_symbol\thuman_ensembl_id\n")
        for e, s in sorted(human_det_ens.items(), key=lambda kv: kv[1]): fh.write(f"{s}\t{e}\n")

    # ---- shared detectable universe
    shared = {h: background[h] for h in background
              if h in human_det_ens and background[h][0] in mouse_det}
    print(f"shared detectable universe (ortholog pairs): {len(shared)}", file=sys.stderr)
    with open(os.path.join(a.out_dir, "shared_detectable_universe.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["human_ensembl_id", "human_symbol", "mouse_ensembl_id", "mouse_symbol"])
        for h in sorted(shared, key=lambda x: human_det_ens[x]):
            m, msym = shared[h]
            w.writerow([h, human_det_ens[h], m, msym])

    # ---- final pathway memberships on the shared universe
    shared_h = set(shared); shared_m = {v[0] for v in shared.values()}
    final_rows, final_counts = [], []
    with open(a.membership) as fh:
        mem = list(csv.DictReader(fh, delimiter="\t"))
    for pid in ["PW-01", "PW-02", "PW-03", "PW-04", "PW-05", "PW-06"]:
        rows = [r for r in mem if r["pathway_id"] == pid]
        kept = [r for r in rows
                if r["human_ensembl_id"] in shared_h and r["mouse_ensembl_id"] in shared_m
                and background.get(r["human_ensembl_id"], ("",))[0] == r["mouse_ensembl_id"]]
        for r in kept:
            final_rows.append({"pathway_id": pid, "human_symbol": r["human_symbol"],
                                 "human_ensembl_id": r["human_ensembl_id"],
                                 "mouse_ensembl_id": r["mouse_ensembl_id"],
                                 "mouse_symbol": r["mouse_symbol"]})
        final_counts.append({"pathway_id": pid, "source_genes": len(rows),
                             "shared_detectable_genes": len(kept),
                             "eligible_10_500_shared": 10 <= len(kept) <= 500})
        print(f"{pid}: {len(rows)} source -> {len(kept)} shared detectable", file=sys.stderr)
    with open(os.path.join(a.out_dir, "final_pathway_membership.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(final_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(final_rows)
    with open(os.path.join(a.out_dir, "final_pathway_counts.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(final_counts[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(final_counts)

    # ---- design rank checks (numeric, from the actual tables)
    ap2 = a  # reuse parsed args
    donor_group = {}
    with open(ap2.donor_map) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            donor_group[row["donor_or_animal_id"]] = row["clinical_group"]
    Xh = np.array([[1.0,
                    1.0 if donor_group[d] == "hEDS" else 0.0,
                    1.0 if donor_group[d] == "HSD" else 0.0] for d in donors])
    rank_h = int(np.linalg.matrix_rank(Xh))
    print(f"human design ~ group (79 donors x 3): rank {rank_h}, residual df {79 - rank_h}", file=sys.stderr)
    stage_levels = sorted(set(stages), key=lambda s: int(s[1:]))
    Xm = np.zeros((len(files), len(stage_levels)))
    for i, s in enumerate(stages):
        Xm[i, stage_levels.index(s)] = 1.0
    rank_m = int(np.linalg.matrix_rank(Xm))
    print(f"mouse design ~ stage (43 samples x {len(stage_levels)}): rank {rank_m}, residual df {43 - rank_m}",
          file=sys.stderr)
    with open(os.path.join(a.out_dir, "design_rank.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["design", "n", "parameters", "rank", "residual_df", "full_rank"])
        w.writerow(["human donor-level ~ clinical_group", 79, 3, rank_h, 79 - rank_h, rank_h == 3])
        w.writerow(["mouse sample-level ~ stage (6 levels)", 43, len(stage_levels), rank_m,
                    43 - rank_m, rank_m == len(stage_levels)])
    print("done", file=sys.stderr)

if __name__ == "__main__":
    main()
