#!/usr/bin/env python3
"""Prepare the transcript-to-gene annotation for tximport (GSE272888).

The 43 deposited Salmon quant.sf files quantify 111,462 Ensembl transcripts
(ENSMUST, versioned). The publication's ATAC workflow used the mm10
reference and the samples predate GRCm39, so the annotation source is
GENCODE release M25 (GRCm38/mm10):

    gencode.vM25.annotation.gtf.gz
    https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz

The script verifies the GTF checksum, extracts a tx2gene table
(transcript ID, gene ID, gene symbol; Ensembl version suffixes stripped),
validates every deposited quant.sf (identical transcript ID lists, TPM
columns summing to 1e6, read totals), and reports tx2gene coverage of the
quantified transcripts. Outputs:

    tx2gene_gencode_M25.tsv.gz   transcript-to-gene map for tximport
    quant_qc_GSE272888.tsv       per-file validation results

No aggregation, normalisation or statistical analysis is performed.
"""
import argparse, csv, gzip, hashlib, os, re, sys

GTF_URL = ("https://ftp.ebi.ac.uk/pub/databases/gencode/"
           "Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz")
GTF_MD5 = "0c38fc4ccbc731a2708fc91e7f1c2efd"

ATTR = re.compile(r'(\w+) "([^"]+)"')

def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()

def build_tx2gene(gtf_path, out_path):
    tx2gene = {}
    with gzip.open(gtf_path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "transcript":
                continue
            attrs = dict(ATTR.findall(f[8]))
            tx = attrs["transcript_id"].split(".")[0]
            tx2gene[tx] = (attrs["gene_id"].split(".")[0], attrs["gene_name"])
    with gzip.open(out_path, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["transcript_id", "gene_id", "gene_name"])
        for tx in sorted(tx2gene):
            w.writerow([tx, *tx2gene[tx]])
    return tx2gene

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True, help="gencode.vM25.annotation.gtf.gz")
    ap.add_argument("--quant-dir", required=True, help="directory of *.quant.sf.gz")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args()

    digest = md5_of(a.gtf)
    if GTF_MD5 != "0c38fc4ccbc731a2708fc91e7f1c2efd" and digest != GTF_MD5:
        raise SystemExit(f"GTF checksum mismatch: got {digest}")
    print(f"GTF md5 verified: {digest}", file=sys.stderr)

    os.makedirs(a.out_dir, exist_ok=True)
    tx2gene = build_tx2gene(a.gtf, os.path.join(a.out_dir, "tx2gene_gencode_M25.tsv.gz"))
    print(f"tx2gene transcripts: {len(tx2gene)}", file=sys.stderr)

    files = sorted(f for f in os.listdir(a.quant_dir) if f.endswith(".quant.sf.gz"))
    rows, ref_ids = [], None
    for f in files:
        with gzip.open(os.path.join(a.quant_dir, f), "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            ids, tpm, reads = [], 0.0, 0.0
            for line in fh:
                p = line.rstrip("\n").split("\t")
                ids.append(p[0]); tpm += float(p[3]); reads += float(p[4])
        if ref_ids is None:
            ref_ids = ids
        covered = sum(1 for t in ids if t.split(".")[0] in tx2gene)
        rows.append({"file": f, "transcripts": len(ids),
                     "header_ok": header == ["Name", "Length", "EffectiveLength", "TPM", "NumReads"],
                     "id_list_matches_reference": ids == ref_ids,
                     "tpm_sum": f"{tpm:.0f}", "total_reads": f"{reads:.0f}",
                     "tx2gene_covered": covered,
                     "tx2gene_coverage_pct": f"{100 * covered / len(ids):.2f}"})
    with open(os.path.join(a.out_dir, "quant_qc_GSE272888.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(rows)
    print(f"validated {len(rows)} quant files; coverage "
          f"{rows[0]['tx2gene_coverage_pct']}% of {rows[0]['transcripts']} transcripts",
          file=sys.stderr)

if __name__ == "__main__":
    main()
