#!/usr/bin/env python3
"""Build versioned pathway membership and human-mouse orthology resources.

Pathways:
    PW-01  Reactome R-HSA-1474244   PW-04  Reactome R-HSA-2028269
    PW-02  Reactome R-HSA-1474290   PW-05  Reactome R-HSA-449147
    PW-03  Reactome R-HSA-170834    PW-06  GO:0035989 (tendon development)

Sources (versions and checksums are recorded in the coverage report):
    Reactome v98, ReactomePathways.gmt.zip (gene symbols per pathway)
    Gene Ontology, go-basic.obo (data-version releases/2026-07-26)
    GOA human annotations, goa_human.gaf.gz (generated 2026-05-21)
    Ensembl Compara via BioMart (human gene -> mouse homologue table)
    Human universe: AmpliSeq panel symbols (GSE218012 sample matrix rows)
    Mouse universe: GENCODE M25 genes with >= 1 quantified transcript
                    (tx2gene_gencode_M25.tsv.gz from the mouse QC stage)

GO membership for PW-06 = genes annotated (without a NOT qualifier) to
GO:0035989 or to any descendant term (is_a / part_of transitive closure),
which is the standard GO annotation-propagation rule.

Orthology is restricted to Ensembl Compara ortholog_one2one pairs.
Eligibility window: 10-500 eligible genes per pathway and universe;
ineligible pathways are reported, never substituted.

No differential expression or enrichment is performed.
"""
import argparse, csv, gzip, os, re, sys
from collections import defaultdict

PATHWAYS = [
    ("PW-01", "R-HSA-1474244", "Reactome"),
    ("PW-02", "R-HSA-1474290", "Reactome"),
    ("PW-03", "R-HSA-170834", "Reactome"),
    ("PW-04", "R-HSA-2028269", "Reactome"),
    ("PW-05", "R-HSA-449147", "Reactome"),
    ("PW-06", "GO:0035989", "Gene Ontology"),
]

def load_reactome(gmt_path):
    sets, names = {}, {}
    with open(gmt_path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) > 2:
                names[p[1]] = p[0]
                sets[p[1]] = sorted(set(p[2:]))
    return sets, names

def go_descendants(obo_path, root):
    parents = defaultdict(set)
    names = {}
    cur = None
    with open(obo_path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line == "[Term]":
                cur = True; continue
            if line.startswith("["):
                cur = None; continue
            if not cur:
                continue
            if line.startswith("id: "):
                cur_id = line[4:].strip()
            elif line.startswith("name: "):
                names[cur_id] = line[6:].strip()
            elif line.startswith("is_a: "):
                parents[cur_id].add(line[6:].split("!")[0].strip())
            elif line.startswith("relationship: part_of "):
                parents[cur_id].add(line[len("relationship: part_of "):].split("!")[0].strip())
    children = defaultdict(set)
    for child, ps in parents.items():
        for p in ps:
            children[p].add(child)
    desc, stack = set(), [root]
    while stack:
        t = stack.pop()
        if t in desc: continue
        desc.add(t); stack.extend(children.get(t, ()))
    return desc, names

def load_go_genes(gaf_path, termset):
    genes = set(); n_ann = 0
    with gzip.open(gaf_path, "rt") as fh:
        for line in fh:
            if line.startswith("!"): continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 13: continue
            if p[4] in termset and "NOT" not in p[3] and p[12] == "taxon:9606":
                genes.add(p[2]); n_ann += 1
    return sorted(genes), n_ann

def load_biomart(path):
    sym2ens = defaultdict(set); ens2mouse = defaultdict(list)
    with open(path) as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            ens = row["Gene stable ID"]; sym = row["Gene name"]
            if sym: sym2ens[sym].add(ens)
            m = row["Mouse gene stable ID"]
            if m:
                ens2mouse[ens].append((m, row["Mouse gene name"],
                                        row["Mouse homology type"]))
    return sym2ens, ens2mouse

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gmt", required=True)
    ap.add_argument("--obo", required=True)
    ap.add_argument("--gaf", required=True)
    ap.add_argument("--biomart", required=True)
    ap.add_argument("--panel-matrix", required=True, help="GSE218012_sample_RPM.csv.gz")
    ap.add_argument("--tx2gene", required=True, help="tx2gene_gencode_M25.tsv.gz")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    reactome, rnames = load_reactome(a.gmt)
    desc, gnames = go_descendants(a.obo, "GO:0035989")
    go_genes, go_ann = load_go_genes(a.gaf, desc)
    print(f"GO:0035989 descendant terms (incl. self): {len(desc)}; "
          f"human genes annotated: {len(go_genes)} from {go_ann} annotations", file=sys.stderr)
    with open(os.path.join(a.out_dir, "go_0035989_descendant_terms.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t"); w.writerow(["go_term", "term_name"])
        for t in sorted(desc): w.writerow([t, gnames.get(t, "")])

    sym2ens, ens2mouse = load_biomart(a.biomart)

    with gzip.open(a.panel_matrix, "rt") as fh:
        panel = {ln.split(",", 1)[0] for ln in fh if not ln.startswith("gene")}
    print(f"panel symbols: {len(panel)}", file=sys.stderr)

    mouse_genes, mouse_sym2id = {}, defaultdict(set)
    with gzip.open(a.tx2gene, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            mouse_genes[r["gene_id"]] = r["gene_name"]
            mouse_sym2id[r["gene_name"].lower()].add(r["gene_id"])
    print(f"mouse M25 quantified genes: {len(mouse_genes)}", file=sys.stderr)

    source_sets, pname = {}, {}
    for pid, ext, src in PATHWAYS:
        if src == "Reactome":
            source_sets[pid] = reactome[ext]; pname[pid] = rnames[ext]
        else:
            source_sets[pid] = go_genes; pname[pid] = gnames.get(ext, "tendon development")

    rows, counts = [], []
    elig_h, elig_m = {}, {}
    for pid, ext, src in PATHWAYS:
        genes = source_sets[pid]
        eh, em = set(), set()
        for g in genes:
            enss = sym2ens.get(g, set())
            if len(enss) == 1:
                ens, sym_status = next(iter(enss)), "ok"
            elif len(enss) > 1:
                ens, sym_status = "", "ambiguous: symbol maps to multiple Ensembl genes"
            else:
                ens, sym_status = "", "unmapped: no Ensembl gene for symbol"
            otype, mid, msym, obasis = "", "", "", ""
            if ens:
                orths = ens2mouse.get(ens, [])
                types = {t for _, _, t in orths}
                if len(orths) == 1 and orths[0][2] == "ortholog_one2one":
                    otype = "ortholog_one2one"; mid, msym = orths[0][0], orths[0][1]
                elif not orths:
                    otype = "no mouse ortholog in Compara"
                else:
                    otype = "non-one-to-one: " + ";".join(sorted(types))
            in_panel = g in panel
            in_mouse, mbasis = False, ""
            if mid:
                if mid in mouse_genes:
                    in_mouse, mbasis = True, "ensembl_id"
                elif msym and msym.lower() in mouse_sym2id:
                    in_mouse, mbasis = True, "symbol_fallback"
                    mid = sorted(mouse_sym2id[msym.lower()])[0]
            e_h = in_panel
            e_m = bool(mid) and in_mouse
            if e_h: eh.add(g)
            if e_m: em.add(mid)
            rows.append({"pathway_id": pid, "pathway_name": pname[pid], "source": src,
                         "external_id": ext, "human_symbol": g,
                         "human_ensembl_id": ens, "symbol_mapping_status": sym_status,
                         "in_ampliseq_panel": in_panel, "orthology_type": otype,
                         "mouse_ensembl_id": mid, "mouse_symbol": msym,
                         "mouse_mapping_basis": mbasis,
                         "in_mouse_gencode_m25_quantified": in_mouse,
                         "eligible_human": e_h, "eligible_mouse": e_m})
        elig_h[pid], elig_m[pid] = eh, em
        counts.append({"pathway_id": pid, "pathway_name": pname[pid], "source": src,
                       "external_id": ext, "source_genes": len(genes),
                       "eligible_human_panel": len(eh), "eligible_mouse_m25": len(em),
                       "human_eligible_10_500": 10 <= len(eh) <= 500,
                       "mouse_eligible_10_500": 10 <= len(em) <= 500})
        print(f"{pid} {pname[pid]}: source {len(genes)} -> panel {len(eh)} -> mouse {len(em)}",
              file=sys.stderr)

    with open(os.path.join(a.out_dir, "pathway_membership.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    with open(os.path.join(a.out_dir, "pathway_counts.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(counts[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(counts)

    def jaccard(x, y):
        return len(x & y) / len(x | y) if (x | y) else 0.0
    with open(os.path.join(a.out_dir, "pathway_jaccard.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        ids = [p for p, _, _ in PATHWAYS]
        w.writerow(["set", "pathway"] + ids)
        for label, sets in [("source_human_symbols", {p: set(source_sets[p]) for p in ids}),
                            ("eligible_human_panel", elig_h),
                            ("eligible_mouse_m25", elig_m)]:
            for p in ids:
                w.writerow([label, p] + [f"{jaccard(sets[p], sets[q]):.3f}" for q in ids])
    print("wrote membership, counts, jaccard, GO descendants", file=sys.stderr)

if __name__ == "__main__":
    main()
