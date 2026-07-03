#!/usr/bin/env python3
"""
04_build_annotation.py — Parse GENCODE GTF to generate genomic feature BEDs.

Cached per genome build in reference/{genome}/annotation/.
Generates:
  - tss_{window}bp.sorted.bed   (TSS +/- window, for promoter anchoring)
  - promoter.sorted.bed          (TSS +/- 500bp, for annotation)
  - exon.sorted.bed
  - TTS.sorted.bed               (transcription termination site +/- 500bp)
  - gene_body.sorted.bed

Usage:
  python 04_build_annotation.py <genome> <tss_window> <pipeline_dir>
"""

import gzip
import os
import subprocess
import sys


def parse_gtf_attributes(attr_str):
    """Parse GTF attribute string into dict."""
    attrs = {}
    for field in attr_str.strip().split(";"):
        field = field.strip()
        if not field:
            continue
        key, _, val = field.partition(" ")
        attrs[key] = val.strip('"')
    return attrs


def build_annotation(genome, tss_window, pipeline_dir):
    ref_dir = os.path.join(pipeline_dir, "reference", genome)
    annot_dir = os.path.join(ref_dir, "annotation")
    os.makedirs(annot_dir, exist_ok=True)

    # Determine GTF path
    if genome == "hg19":
        gtf_gz = os.path.join(ref_dir, "gencode.v19.annotation.gtf.gz")
    elif genome == "hg38":
        gtf_gz = os.path.join(ref_dir, "gencode.v44.annotation.gtf.gz")
    else:
        sys.exit(f"ERROR: Unknown genome '{genome}'")

    if not os.path.exists(gtf_gz):
        sys.exit(f"ERROR: GTF not found: {gtf_gz}\n  Run scripts/00_setup_reference.sh first")

    chrom_sizes = os.path.join(ref_dir, f"{genome}.canonical.chrom.sizes")

    # Read canonical chromosomes
    canonical = set()
    with open(chrom_sizes) as f:
        for line in f:
            canonical.add(line.split("\t")[0])

    # Check if all outputs already exist
    tss_file = os.path.join(annot_dir, f"tss_{tss_window}bp.sorted.bed")
    promoter_file = os.path.join(annot_dir, "promoter.sorted.bed")
    exon_file = os.path.join(annot_dir, "exon.sorted.bed")
    tts_file = os.path.join(annot_dir, "TTS.sorted.bed")
    genebody_file = os.path.join(annot_dir, "gene_body.sorted.bed")

    all_exist = all(os.path.exists(f) for f in
                    [tss_file, promoter_file, exon_file, tts_file, genebody_file])
    if all_exist:
        print(f"  Annotation BEDs already exist in {annot_dir}, skipping")
        return annot_dir

    print(f"  Parsing {os.path.basename(gtf_gz)}...")

    # Collect features from GTF
    genes = {}       # gene_id -> {chr, start, end, strand, name, type, tss}
    exons = []       # (chr, start, end)

    with gzip.open(gtf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9:
                continue

            chrom, _, feature, start, end = cols[0], cols[1], cols[2], int(cols[3]), int(cols[4])
            strand = cols[6]
            attrs = parse_gtf_attributes(cols[8])

            if chrom not in canonical:
                continue

            gene_id = attrs.get("gene_id", "").split(".")[0]
            gene_name = attrs.get("gene_name", "")
            gene_type = attrs.get("gene_type", "")

            if feature == "gene":
                # GTF is 1-based closed; convert to 0-based half-open
                bed_start = start - 1
                bed_end = end
                # For + strand: TSS = start (0-based)
                # For - strand: TSS = end - 1 (last base in 0-based coords)
                tss = bed_start if strand == "+" else (bed_end - 1)
                genes[gene_id] = {
                    "chr": chrom, "start": bed_start, "end": bed_end,
                    "strand": strand, "name": gene_name, "type": gene_type,
                    "tss": tss
                }
            elif feature == "exon":
                exons.append((chrom, start - 1, end))

    print(f"    Genes: {len(genes)}, Exons: {len(exons)}")

    # ── Write TSS window BED ──────────────────────────────────────────
    with open(tss_file + ".tmp", "w") as f:
        for gid, g in genes.items():
            s = max(0, g["tss"] - tss_window)
            e = g["tss"] + tss_window
            f.write(f"{g['chr']}\t{s}\t{e}\t{gid}\t{g['name']}\t{g['type']}\t{g['strand']}\t{g['tss']}\n")
    _sort_bed(tss_file + ".tmp", tss_file)

    # ── Write promoter BED (TSS +/- 500bp, for annotation) ───────────
    with open(promoter_file + ".tmp", "w") as f:
        for gid, g in genes.items():
            s = max(0, g["tss"] - 500)
            e = g["tss"] + 500
            f.write(f"{g['chr']}\t{s}\t{e}\n")
    _sort_bed(promoter_file + ".tmp", promoter_file)

    # ── Write exon BED ────────────────────────────────────────────────
    with open(exon_file + ".tmp", "w") as f:
        for chrom, start, end in exons:
            f.write(f"{chrom}\t{start}\t{end}\n")
    _sort_bed(exon_file + ".tmp", exon_file)

    # ── Write TTS BED (transcription termination site +/- 500bp) ─────
    with open(tts_file + ".tmp", "w") as f:
        for gid, g in genes.items():
            tts = g["end"] if g["strand"] == "+" else g["start"]
            s = max(0, tts - 500)
            e = tts + 500
            f.write(f"{g['chr']}\t{s}\t{e}\n")
    _sort_bed(tts_file + ".tmp", tts_file)

    # ── Write gene body BED ───────────────────────────────────────────
    with open(genebody_file + ".tmp", "w") as f:
        for gid, g in genes.items():
            f.write(f"{g['chr']}\t{g['start']}\t{g['end']}\n")
    _sort_bed(genebody_file + ".tmp", genebody_file)

    print(f"  Annotation BEDs written to {annot_dir}")
    return annot_dir


def _sort_bed(infile, outfile):
    """Sort BED file by chrom and start, then remove temp."""
    subprocess.run(
        f"sort -k1,1 -k2,2n '{infile}' > '{outfile}'",
        shell=True, check=True
    )
    os.remove(infile)


if __name__ == "__main__":
    if len(sys.argv) != 4:
        print(f"Usage: {sys.argv[0]} <genome> <tss_window> <pipeline_dir>")
        sys.exit(1)
    genome = sys.argv[1]
    tss_window = int(sys.argv[2])
    pipeline_dir = sys.argv[3]
    build_annotation(genome, tss_window, pipeline_dir)
