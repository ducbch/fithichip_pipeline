#!/usr/bin/env python3
"""
05_annotate_loops.py — Filter FitHiChIP loops for promoter-anchored interactions
and annotate interacting bins with genomic features.

Reads ALL loops (not Q-value filtered) from FitHiChIP.interactions_FitHiC.bed,
so the final table contains both significant and non-significant interactions.

Usage:
  python 05_annotate_loops.py <genome> <tss_window> <pipeline_dir> <sample_dir> <sample_name>
"""

import os
import subprocess
import sys
import tempfile


def find_fithichip_output(sample_dir):
    """Find the FitHiChIP.interactions_FitHiC.bed file in the output tree."""
    fithichip_dir = os.path.join(sample_dir, "fithichip")
    for root, dirs, files in os.walk(fithichip_dir):
        for f in files:
            if f == "FitHiChIP.interactions_FitHiC.bed":
                return os.path.join(root, f)
    return None


def annotate_loops(genome, tss_window, pipeline_dir, sample_dir, sample_name):
    annot_dir = os.path.join(pipeline_dir, "reference", genome, "annotation")
    tss_bed = os.path.join(annot_dir, f"tss_{tss_window}bp.sorted.bed")
    promoter_bed = os.path.join(annot_dir, "promoter.sorted.bed")
    exon_bed = os.path.join(annot_dir, "exon.sorted.bed")
    tts_bed = os.path.join(annot_dir, "TTS.sorted.bed")
    genebody_bed = os.path.join(annot_dir, "gene_body.sorted.bed")

    for f in [tss_bed, promoter_bed, exon_bed, tts_bed, genebody_bed]:
        if not os.path.exists(f):
            sys.exit(f"ERROR: Annotation file not found: {f}\n  Run 04_build_annotation.py first")

    # Find FitHiChIP output
    loops_file = find_fithichip_output(sample_dir)
    if not loops_file:
        sys.exit("ERROR: FitHiChIP.interactions_FitHiC.bed not found in fithichip output")

    print(f"  Loop file: {loops_file}")

    # Count loops (skip header)
    with open(loops_file) as f:
        header = f.readline()
        total = sum(1 for _ in f)
    print(f"  Total loops: {total}")

    # ── Extract anchors ───────────────────────────────────────────────
    # Anchor1 = cols 1-3, Anchor2 = cols 4-6
    # Add line index for tracking back to original loop
    tmpdir = tempfile.mkdtemp(prefix="hichip_annot_")

    anchor1_bed = os.path.join(tmpdir, "anchor1.bed")
    anchor2_bed = os.path.join(tmpdir, "anchor2.bed")

    with open(loops_file) as fin, \
         open(anchor1_bed, "w") as a1, \
         open(anchor2_bed, "w") as a2:
        next(fin)  # skip header
        for idx, line in enumerate(fin):
            cols = line.rstrip("\n").split("\t")
            # anchor1: chr1, start1, end1, idx
            a1.write(f"{cols[0]}\t{cols[1]}\t{cols[2]}\t{idx}\n")
            # anchor2: chr2, start2, end2, idx
            a2.write(f"{cols[3]}\t{cols[4]}\t{cols[5]}\t{idx}\n")

    # Sort anchors
    for bed in [anchor1_bed, anchor2_bed]:
        sorted_bed = bed + ".sorted"
        subprocess.run(f"sort -k1,1 -k2,2n '{bed}' > '{sorted_bed}'", shell=True, check=True)
        os.rename(sorted_bed, bed)

    # ── Intersect anchors with TSS windows ────────────────────────────
    # TSS BED columns: chr, start, end, geneID, geneName, geneType, strand, tss_pos
    a1_tss = os.path.join(tmpdir, "anchor1_tss.bed")
    a2_tss = os.path.join(tmpdir, "anchor2_tss.bed")

    subprocess.run(
        f"bedtools intersect -a '{anchor1_bed}' -b '{tss_bed}' -wa -wb -sorted > '{a1_tss}'",
        shell=True, check=True
    )
    subprocess.run(
        f"bedtools intersect -a '{anchor2_bed}' -b '{tss_bed}' -wa -wb -sorted > '{a2_tss}'",
        shell=True, check=True
    )

    print(f"  Anchor1-TSS overlaps: {_count_lines(a1_tss)}")
    print(f"  Anchor2-TSS overlaps: {_count_lines(a2_tss)}")

    # ── Load original loop data ───────────────────────────────────────
    loops = []
    with open(loops_file) as f:
        next(f)  # skip header
        for line in f:
            cols = line.rstrip("\n").split("\t")
            loops.append(cols)

    # ── Build promoter-interaction table ──────────────────────────────
    # For each TSS overlap, create a row:
    #   TSS_Chr, TSSs, GeneID, GeneName, GeneType,
    #   Promoter_bin_Chr, Promoter_bin_Start, Promoter_bin_End,
    #   Interacting_bin_Chr, Interacting_bin_Start, Interacting_bin_End,
    #   contact_count, q_value

    rows = []  # (tss_chr, tss_pos, gene_id, gene_name, gene_type,
               #  prom_chr, prom_start, prom_end,
               #  inter_chr, inter_start, inter_end,
               #  contact, qvalue)

    # Parse anchor1-TSS overlaps: anchor1 is promoter, anchor2 is interacting
    with open(a1_tss) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            idx = int(cols[3])
            loop = loops[idx]
            # TSS info from the TSS bed overlap (cols 4-11)
            tss_chr = cols[4]
            gene_id = cols[7]
            gene_name = cols[8]
            gene_type = cols[9]
            tss_pos = cols[11]
            # Promoter bin = anchor1
            prom_chr, prom_start, prom_end = loop[0], loop[1], loop[2]
            # Interacting bin = anchor2
            inter_chr, inter_start, inter_end = loop[3], loop[4], loop[5]
            # Contact count = col 7 (0-indexed: col 6)
            contact = loop[6]
            # Q-value = last column
            qvalue = loop[-1]
            rows.append((tss_chr, tss_pos, gene_id, gene_name, gene_type,
                         prom_chr, prom_start, prom_end,
                         inter_chr, inter_start, inter_end,
                         contact, qvalue))

    # Parse anchor2-TSS overlaps: anchor2 is promoter, anchor1 is interacting
    with open(a2_tss) as f:
        for line in f:
            cols = line.rstrip("\n").split("\t")
            idx = int(cols[3])
            loop = loops[idx]
            tss_chr = cols[4]
            gene_id = cols[7]
            gene_name = cols[8]
            gene_type = cols[9]
            tss_pos = cols[11]
            # Promoter bin = anchor2
            prom_chr, prom_start, prom_end = loop[3], loop[4], loop[5]
            # Interacting bin = anchor1
            inter_chr, inter_start, inter_end = loop[0], loop[1], loop[2]
            contact = loop[6]
            qvalue = loop[-1]
            rows.append((tss_chr, tss_pos, gene_id, gene_name, gene_type,
                         prom_chr, prom_start, prom_end,
                         inter_chr, inter_start, inter_end,
                         contact, qvalue))

    print(f"  Promoter-anchored rows (pre-annotation): {len(rows)}")

    # ── Annotate interacting bins ─────────────────────────────────────
    # Write interacting bin coordinates to a temp BED for bedtools intersect
    inter_bed = os.path.join(tmpdir, "interacting_bins.bed")
    with open(inter_bed, "w") as f:
        for i, row in enumerate(rows):
            f.write(f"{row[8]}\t{row[9]}\t{row[10]}\t{i}\n")

    inter_sorted = inter_bed + ".sorted"
    subprocess.run(f"sort -k1,1 -k2,2n '{inter_bed}' > '{inter_sorted}'", shell=True, check=True)
    os.rename(inter_sorted, inter_bed)

    # Intersect with each feature type
    features = {
        "promoter-TS": promoter_bed,
        "exon": exon_bed,
        "TTS": tts_bed,
        "gene_body": genebody_bed,
    }

    # Track annotation per row index — first match wins (priority order)
    annotation = {}
    priority = ["promoter-TS", "exon", "TTS", "gene_body"]

    for feat_name in priority:
        feat_bed = features[feat_name]
        out = os.path.join(tmpdir, f"inter_{feat_name}.bed")
        subprocess.run(
            f"bedtools intersect -a '{inter_bed}' -b '{feat_bed}' -wa -sorted -u > '{out}'",
            shell=True, check=True
        )
        with open(out) as f:
            for line in f:
                cols = line.rstrip("\n").split("\t")
                idx = int(cols[3])
                if idx not in annotation:
                    # gene_body overlap without exon overlap = intron
                    if feat_name == "gene_body":
                        annotation[idx] = "intron"
                    else:
                        annotation[idx] = feat_name

    # Default: intergenic
    for i in range(len(rows)):
        if i not in annotation:
            annotation[i] = "Intergenic"

    # ── Write final table ─────────────────────────────────────────────
    final_dir = os.path.join(sample_dir, "final_table")
    os.makedirs(final_dir, exist_ok=True)
    out_file = os.path.join(final_dir, f"{sample_name}_promoter_HiChIP_interactions.tsv")

    header = "\t".join([
        "TSS_Chr", "TSSs", "GeneID", "GeneName", "GeneType",
        "Promoter_bin_Chr", "Promoter_bin_Start", "Promoter_bin_End",
        "Interacting_bin_Chr", "Interacting_bin_Start", "Interacting_bin_End",
        "Annotation_of_bin",
        f"{sample_name}_Raw_contact", f"{sample_name}_Q_value"
    ])

    with open(out_file, "w") as f:
        f.write(header + "\n")
        for i, row in enumerate(rows):
            annot = annotation[i]
            f.write("\t".join(list(row[:11]) + [annot, row[11], row[12]]) + "\n")

    print(f"  Final table: {out_file}")
    print(f"  Total rows: {len(rows)}")

    # ── Cleanup ───────────────────────────────────────────────────────
    import shutil
    shutil.rmtree(tmpdir)

    # Print summary
    from collections import Counter
    annot_counts = Counter(annotation.values())
    print(f"  Annotation summary:")
    for k in ["promoter-TS", "exon", "TTS", "intron", "Intergenic"]:
        print(f"    {k}: {annot_counts.get(k, 0)}")


def _count_lines(filepath):
    with open(filepath) as f:
        return sum(1 for _ in f)


if __name__ == "__main__":
    if len(sys.argv) != 6:
        print(f"Usage: {sys.argv[0]} <genome> <tss_window> <pipeline_dir> <sample_dir> <sample_name>")
        sys.exit(1)
    annotate_loops(sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5])
