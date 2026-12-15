#!/usr/bin/env python3
"""
Merge per-sample ONT QC (ont_strand_qc.py JSON), polyA site summary and gene
counts into one qc_summary.tsv with a qc_pass flag and the reasons for a fail.

A sample passes only if every threshold holds. Thresholds are placeholders
until the Flow / DeepMind definition of 'pass' is fixed; all are parameters.
"""
import argparse
import csv
import json
import os
import re
import sys


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--qc_json", nargs="+", required=True)
    p.add_argument("--pas_summary", default=None)
    p.add_argument("--gene_counts", default=None, help="bambu counts_gene.txt (genes x samples)")
    p.add_argument("--gene_min_reads", type=float, default=1)
    p.add_argument("--min_mapped_reads", type=float, default=250000)
    p.add_argument("--min_pct_mapped", type=float, default=60)
    p.add_argument("--min_strand_specificity", type=float, default=0.9)
    p.add_argument("--min_genes", type=int, default=5000)
    p.add_argument("--min_pct_exonic", type=float, default=50)
    p.add_argument("--max_pct_rrna", type=float, default=20)
    p.add_argument("--rseqc_dir", default=None, help="folder of <sample>.read_distribution.txt (RSeQC)")
    p.add_argument("--qualimap_dir", default=None, help="folder of <sample>.qualimap_rnaseq.txt (Qualimap rnaseq)")
    p.add_argument("--out", default="qc_summary.tsv")
    return p.parse_args()


def read_distribution(folder):
    """RSeQC read_distribution: % of all tags in CDS, 5'UTR, 3'UTR and introns; intergenic = the rest.
    Same definition as nf-core/rnaseq + MultiQC (tags / Total Tags)."""
    out = {}
    if not folder or not os.path.isdir(folder):
        return out
    for f in os.listdir(folder):
        if not f.endswith(".read_distribution.txt"):
            continue
        txt = open(os.path.join(folder, f)).read()
        m = re.search(r"Total Tags\s+(\d+)", txt)
        if not m or int(m.group(1)) == 0:
            continue
        tot = int(m.group(1))
        g = {k: int(v) for k, v in re.findall(r"^(\S+)\s+\d+\s+(\d+)\s+\S+\s*$", txt, re.M)}
        p = {k: 100.0 * g.get(k, 0) / tot for k in ("CDS_Exons", "5'UTR_Exons", "3'UTR_Exons", "Introns")}
        out[f[: -len(".read_distribution.txt")]] = {
            "pct_CDS": round(p["CDS_Exons"], 2),
            "pct_5UTR": round(p["5'UTR_Exons"], 2),
            "pct_3UTR": round(p["3'UTR_Exons"], 2),
            "pct_intron": round(p["Introns"], 2),
            "pct_intergenic": round(100.0 - sum(p.values()), 2),
        }
    return out


def qualimap_bias(folder):
    """Qualimap rnaseq '5'-3' bias' (median 5' coverage / median 3' coverage over the top transcripts)."""
    out = {}
    if not folder or not os.path.isdir(folder):
        return out
    for f in os.listdir(folder):
        if not f.endswith(".qualimap_rnaseq.txt"):
            continue
        m = re.search(r"^\s*5'-3' bias\s*=\s*(\S+)", open(os.path.join(folder, f)).read(), re.M)
        if m:
            out[f[: -len(".qualimap_rnaseq.txt")]] = m.group(1).replace(",", ".")
    return out


def qualimap_dropped(folder):
    """Alignments left out of a sample's Qualimap run (CIGARs Qualimap 2.3 cannot read): sample -> count."""
    out = {}
    if not folder or not os.path.isdir(folder):
        return out
    for f in os.listdir(folder):
        if f.endswith(".qualimap_dropped.txt"):
            for line in open(os.path.join(folder, f)):
                p = line.rstrip("\n").split("\t")
                if len(p) >= 2 and p[1].isdigit():
                    out[p[0]] = int(p[1])
    return out


def genes_detected(path, min_reads):
    if not path or not os.path.exists(path):
        return {}
    with open(path) as fh:
        rd = csv.reader(fh, delimiter="\t")
        header = next(rd)
        cols = header[1:]
        # bambu may add a GENEID / TXNAME column; keep only numeric sample columns
        det = [0] * len(cols)
        numeric = [True] * len(cols)
        for row in rd:
            for i, v in enumerate(row[1:]):
                try:
                    if float(v) >= min_reads:
                        det[i] += 1
                except ValueError:
                    numeric[i] = False
    names = [re.sub(r"(\.sorted)?(\.bam)?$", "", c) for c in cols]
    return {n: d for n, d, ok in zip(names, det, numeric) if ok}


def main():
    a = parse_args()
    pas = {}
    if a.pas_summary and os.path.exists(a.pas_summary):
        with open(a.pas_summary) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                pas[r["sample"]] = r
    genes = genes_detected(a.gene_counts, a.gene_min_reads)
    regions = read_distribution(a.rseqc_dir)
    bias = qualimap_bias(a.qualimap_dir)
    dropped = qualimap_dropped(a.qualimap_dir)
    region_cols = ("pct_CDS", "pct_5UTR", "pct_3UTR", "pct_intron", "pct_intergenic")

    rows = []
    for p in sorted(a.qc_json):
        q = json.load(open(p))
        s = q["sample"]
        g = genes.get(s)
        if g is None:  # bambu column names can carry suffixes
            g = next((v for k, v in genes.items() if k.startswith(s) or s.startswith(k)), None)
        notes = []

        def check(ok, msg):
            if not ok:
                notes.append(msg)

        def ge(x, t):
            return x is not None and x >= t

        check(ge(q["uniquely_mapped_reads"], a.min_mapped_reads),
              "uniquely mapped reads %s < %d" % (q["uniquely_mapped_reads"], a.min_mapped_reads))
        check(ge(q["pct_mapped"], a.min_pct_mapped), "mapped %s%% < %s%%" % (q["pct_mapped"], a.min_pct_mapped))
        check(ge(q["strand_specificity"], a.min_strand_specificity),
              "strand specificity %s < %s" % (q["strand_specificity"], a.min_strand_specificity))
        check(ge(q["pct_exonic_bases"], a.min_pct_exonic),
              "exonic bases %s%% < %s%%" % (q["pct_exonic_bases"], a.min_pct_exonic))
        check(q["pct_rRNA"] is not None and q["pct_rRNA"] <= a.max_pct_rrna,
              "rRNA %s%% > %s%%" % (q["pct_rRNA"], a.max_pct_rrna))
        if genes:
            check(g is not None and g >= a.min_genes, "genes detected %s < %d" % (g, a.min_genes))
        pr = pas.get(s, {})
        row = {
            "sample": s,
            "protocol": q["protocol"],
            "raw_reads": q["raw_reads"],
            "mapped_reads": q["mapped_reads"],
            "pct_mapped": q["pct_mapped"],
            "uniquely_mapped_reads": q["uniquely_mapped_reads"],
            "pct_uniquely_mapped": q["pct_uniquely_mapped"],
            "pct_multimapped": q["pct_multimapped"],
            "median_read_length": q["median_read_length"],
            "read_length_n50": q["read_length_n50"],
            "median_aligned_length": q["median_aligned_length"],
            "aligned_bases": q["aligned_bases"],
            "pct_spliced": q["pct_spliced"],
            "pct_exonic_bases": q["pct_exonic_bases"],
            "pct_intronic_bases": q["pct_intronic_bases"],
            "pct_intergenic_bases": q["pct_intergenic_bases"],
            "pct_rRNA": q["pct_rRNA"],
            "pct_chrM": q["pct_chrM"],
            "pct_duplication": "NA",
            "genes_detected": g if g is not None else "NA",
            "pct_strand_assigned": q["pct_strand_assigned"],
            "strand_specificity": q["strand_specificity"],
            "inferred_strandedness": "forward" if q["protocol"] != "cDNA" else "unstranded (strand from splice motif / polyA)",
            "pct_polyA_tail": q["pct_polyA_tail"],
            "read_end_reads": q["read_end_reads"],
            "reads_in_pas": pr.get("reads_in_pas_filtered", "NA"),
            "pas_detected": pr.get("pas_detected", "NA"),
        }
        # RSeQC / Qualimap columns appear only when those steps ran (not with --skip_rna_qc)
        if regions:
            row.update({c: regions.get(s, {}).get(c, "NA") for c in region_cols})
        if bias:
            row["five_to_three_prime_bias"] = bias.get(s, "NA")
            # alignments left out of Qualimap only (bias); 0 for almost every sample
            row["qualimap_dropped_alignments"] = dropped.get(s, 0)
        row.update({
            "qc_pass": "true" if not notes else "false",
            "qc_notes": "; ".join(notes),
        })
        rows.append(row)

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    npass = sum(r["qc_pass"] == "true" for r in rows)
    sys.stderr.write("%d of %d samples pass QC (%.1f%%)\n" % (npass, len(rows), 100.0 * npass / len(rows)))


if __name__ == "__main__":
    main()
