#!/usr/bin/env python3
"""Extract expression values from Ion AmpliSeq CHP files (GSE218012).

The CHP files deposited for GSE218012 use the Affymetrix CALVIN generic
data format written by the Thermo Fisher ampliSeqRNA quantification
analysis (v5.12.0.1). Each file holds one data set ("Quantification") with
20,812 fixed-width rows of 25 bytes:

    bytes 0-3    big-endian int32   per-target integer field (range 1-16;
                                    panel metadata, identical in every file)
    bytes 4-20   ASCII, NUL-padded  target (gene) symbol, truncated at 17
                                    characters (3 panel targets affected)
    bytes 21-24  big-endian float32 log2 scaled-RPM expression value;
                                    a stored 0.0 denotes "not detected"
                                    and is treated as RPM 0

RPM is recovered as 2**value for value > 0. Validation performed on the
C1 sample: the back-transformed values sum to 1.02e6 (RPM normalisation
targets 1e6; the 2% excess is the export's scaling/rounding), and the
highest values fall on COL1A1/COL1A2/EEF1A1 as expected for fibroblasts.

Deposit integrity (found 2026-12-03): 9 of the 200 CHP payloads are
truncated inside their (intact) .gz files - the payloads end mid-alphabet
while their headers still declare 20,812 rows. GEO's own filelist.txt
sizes match the deposited files byte-for-byte, so the truncation is in
the GEO deposit itself. Truncated files are excluded from the matrices
and recorded in the validation table with their surviving row counts.
Consequences: donor P4 (hEDS) has no complete file and drops out of the
donor matrix (79 of 80 donors remain); P5, P7 and H12 are each carried
by a single surviving technical-replicate file.

Second integrity finding: the technical-replicate CHP files for donors
C11 (GSM6732622) and C31 (GSM6732672) are byte-identical duplicates of
each other. One library was deposited under two sample accessions; which
donor it belongs to cannot be determined from the data. Both copies are
excluded from the donor means via --donor-mean-exclusions (each donor
retains its primary and biological replicate); both remain in the
sample matrix, flagged in the validation table.

Usage:
    python3 extract_chp.py --chp-dir data/GSE218012/chp \
        --donor-map computational/metadata/GSE218012_sample_donor_map.tsv \
        --annotation data/GSE218012/suppl/GSE218012_hg19_AmpliSeq_Transcriptome_21K_v1.transcript.csv.gz \
        --out-dir data/GSE218012/matrices \
        --validation-out computational/metadata/chp_unit_validation.tsv \
        --coverage-out computational/metadata/GSE218012_donor_coverage.tsv

Outputs (gzipped CSV; not committed to git):
    GSE218012_sample_RPM.csv.gz        genes x 191 complete samples (RPM)
    GSE218012_donor_mean_RPM.csv.gz    genes x 79 donors (mean RPM over the
                                       donor's complete replicate samples)
    GSE218012_donor_mean_log2RPMp1.csv.gz   log2(mean RPM + 1) of the above
Plus a per-file validation TSV (quantification type, algorithm version,
declared vs present rows, completeness, identifier checksums, value
range) and a donor coverage table. No statistical analysis is performed.
"""
import argparse, csv, gzip, hashlib, io, os, struct, sys
import numpy as np

ROW_START, ROW_STRIDE = 1471, 25

def parse_header_text(raw):
    """Return the CALVIN header bytes. Parameter names are UTF-16BE; values
    are stored per their declared MIME type (here text/ascii), so token
    checks must try both encodings."""
    return raw[:ROW_START]

def header_has(header, token):
    return token.encode() in header or token.encode("utf-16-be") in header

def header_version(header):
    import re
    m = re.findall(rb"\d+\.\d+\.\d+\.\d+", header)
    return m[0].decode() if m else "NOT FOUND"

def read_chp(path):
    with gzip.open(path, "rb") as fh:
        raw = fh.read()
    if raw[0] != 0x3B or raw[1] != 1:
        raise ValueError(f"{path}: not a CALVIN file")
    declared = struct.unpack(">i", raw[1467:1471])[0]
    present = (len(raw) - ROW_START) // ROW_STRIDE
    complete = present >= declared and len(raw) == ROW_START + declared * ROW_STRIDE
    n_rows = min(declared, present)
    header = parse_header_text(raw)
    names, ints, vals = [], [], np.empty(n_rows, dtype=np.float64)
    for i in range(n_rows):
        o = ROW_START + i * ROW_STRIDE
        ints.append(struct.unpack(">i", raw[o:o + 4])[0])
        names.append(raw[o + 4:o + 21].split(b"\x00")[0].decode("ascii"))
        vals[i] = struct.unpack(">f", raw[o + 21:o + 25])[0]
    rpm = np.where(vals > 0, np.power(2.0, vals), 0.0)
    return {"header": header, "names": names, "ints": ints,
            "log2rpm": vals, "rpm": rpm, "declared_rows": declared,
            "present_rows": n_rows, "complete": complete, "bytes": len(raw)}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--chp-dir", required=True)
    ap.add_argument("--donor-map", required=True)
    ap.add_argument("--annotation", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--validation-out", required=True)
    ap.add_argument("--coverage-out", required=True)
    ap.add_argument("--donor-mean-exclusions", default="",
                    help="comma-separated GSM accessions excluded from donor "
                         "means only (e.g. duplicated deposits); they remain "
                         "in the sample matrix")
    a = ap.parse_args()
    mean_excl = {g.strip() for g in a.donor_mean_exclusions.split(",") if g.strip()}

    # Donor map: GSM -> (donor, group, replicate type)
    donor_of, group_of = {}, {}
    with open(a.donor_map) as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            donor_of[row["sample_accession"]] = row["donor_or_animal_id"]
            group_of[row["sample_accession"]] = row["clinical_group"]

    # Annotation: full (untruncated) identifiers
    with gzip.open(a.annotation, "rt") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    annot = {r["transcript_cluster_id"]: r
             for r in csv.DictReader(io.StringIO("".join(lines)))}

    files = sorted(f for f in os.listdir(a.chp_dir) if f.endswith(".chp.gz"))
    if len(files) != 200:
        raise SystemExit(f"expected 200 CHP files, found {len(files)}")

    os.makedirs(a.out_dir, exist_ok=True)
    val_rows, ref_names, ref_ints = [], None, None
    sample_cols, gsms = [], []
    for f in files:
        gsm = f.split("_")[0]
        r = read_chp(os.path.join(a.chp_dir, f))
        if r["complete"] and ref_names is None:
            ref_names, ref_ints = r["names"], r["ints"]
        val_rows.append({
            "file": f, "sample_accession": gsm,
            "quantification": "RPM-normalized" if header_has(r["header"], "RPM-normalized") else "NOT FOUND",
            "algorithm": "ampliSeqRNA" if header_has(r["header"], "ampliSeqRNA") else "NOT FOUND",
            "algorithm_version": header_version(r["header"]),
            "declared_rows": r["declared_rows"],
            "present_rows": r["present_rows"],
            "complete": r["complete"],
            "names_match_reference": (r["names"] == ref_names) if r["complete"] else "",
            "int_field_match_reference": (r["ints"] == ref_ints) if r["complete"] else "",
            "value_min": f"{r['log2rpm'].min():.4f}" if r["present_rows"] else "",
            "value_max": f"{r['log2rpm'].max():.4f}" if r["present_rows"] else "",
            "zero_fraction": f"{(r['log2rpm'] == 0).mean():.4f}" if r["present_rows"] else "",
            "rpm_sum": f"{r['rpm'].sum():.0f}" if r["complete"] else "",
        })
        if r["complete"]:
            sample_cols.append(r["rpm"])
            gsms.append(gsm)

    # Reconcile identifiers: CHP truncates symbols at 17 chars; repair the
    # affected names by unique prefix match against the annotation.
    full_names, repaired = [], []
    for n in ref_names:
        if n in annot:
            full_names.append(n)
        else:
            cands = [k for k in annot if k.startswith(n) and len(k) > len(n)]
            if len(cands) == 1:
                full_names.append(cands[0]); repaired.append((n, cands[0]))
            else:
                full_names.append(n)
    print(f"identifier reconciliation: {len(full_names) - len(repaired)} exact, "
          f"{len(repaired)} repaired by unique prefix: {repaired}", file=sys.stderr)

    mat = np.column_stack(sample_cols)  # genes x complete samples (RPM)
    def write_matrix(path, colnames, m):
        with gzip.open(path, "wt", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["gene_symbol"] + colnames)
            for i, g in enumerate(full_names):
                w.writerow([g] + [f"{v:.4f}" for v in m[i]])
    write_matrix(os.path.join(a.out_dir, "GSE218012_sample_RPM.csv.gz"), gsms, mat)

    def donor_key(d):
        g = group_of[[x for x in donor_of if donor_of[x] == d][0]]
        return (g, d[0], int(d[1:]))
    mean_gsms = [g for g in gsms if g not in mean_excl]
    donors = sorted(set(donor_of[g] for g in mean_gsms), key=donor_key)
    col_of = {g: i for i, g in enumerate(gsms)}
    dmat = np.column_stack([
        mat[:, [col_of[g] for g in mean_gsms if donor_of[g] == d]].mean(axis=1)
        for d in donors])
    write_matrix(os.path.join(a.out_dir, "GSE218012_donor_mean_RPM.csv.gz"), donors, dmat)
    write_matrix(os.path.join(a.out_dir, "GSE218012_donor_mean_log2RPMp1.csv.gz"),
                 donors, np.log2(dmat + 1))

    with open(a.validation_out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(val_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(val_rows)

    all_donors = sorted(set(donor_of.values()), key=donor_key)
    with open(a.coverage_out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["donor_or_animal_id", "clinical_group", "files_total",
                    "files_complete", "files_used", "note"])
        for d in all_donors:
            total = [g for g in donor_of if donor_of[g] == d]
            complete_here = [g for g in total if g in gsms]
            used = [g for g in total if g in mean_gsms]
            note = ""
            if not used:
                note = "excluded from donor matrix: no complete CHP file (deposit truncation)"
            elif len(complete_here) < len(total):
                note = "partial: some replicate files truncated in deposit"
            excl_here = [g for g in total if g in mean_excl]
            if excl_here:
                note = (note + "; " if note else "") + \
                    "excluded from donor mean as duplicated deposit: " + ";".join(sorted(excl_here))
            if len(used) == 1 and len(total) > 1 and not excl_here:
                note = (note + "; " if note else "") + "donor mean rests on a single file"
            w.writerow([d, group_of[total[0]], len(total), len(complete_here),
                        ";".join(sorted(used)), note])
    complete_rows = [r for r in val_rows if r["complete"]]
    ok = all(r["quantification"] == "RPM-normalized" and r["algorithm"] == "ampliSeqRNA"
             and r["algorithm_version"] == "5.12.0.1"
             and r["declared_rows"] == 20812 and r["names_match_reference"]
             and r["int_field_match_reference"] for r in complete_rows)
    print(f"validated {len(val_rows)} CHP files ({len(complete_rows)} complete, "
          f"{len(val_rows) - len(complete_rows)} truncated); complete files all "
          f"unit-consistent: {ok}; donors in matrix: {len(donors)}", file=sys.stderr)

if __name__ == "__main__":
    main()
