# HiChIP FitHiChIP Pipeline

A generalized pipeline for processing HiChIP data through FitHiChIP and annotating chromatin loops with gene-level information.

## Features

- Accepts `.hic`, `.cool`, or `.allValidPairs` input files
- Supports single or multiple replicates with optional merging
- ChIP-seq peaks or HiChIP-inferred peak calling (via FitHiChIP's `PeakInferHiChIP.sh`)
- Works with both hg19 and hg38 genome builds
- Outputs all loops (significant and non-significant) with gene annotation

## Setup

### 1. Install the conda environment and FitHiChIP

```bash
bash setup_env.sh
```

This creates the conda environment at `./hichip-pipeline` and clones [FitHiChIP](https://github.com/ay-lab/FitHiChIP) into `hichip-pipeline/share/FitHiChIP/`.

If conda is not already in your `PATH`, set `CONDA_SH`:

```bash
CONDA_SH=/path/to/conda/etc/profile.d/conda.sh bash setup_env.sh
```

### 2. Download reference files

```bash
bash scripts/00_setup_reference.sh
```

Downloads GENCODE GTF annotations for hg19 and hg38. Chromosome sizes are included in the repository.

### Dependencies

All dependencies are specified in `environment.yml`. Key packages:

**Python (3.10):**
- `numpy`, `scipy`, `networkx` — FitHiChIP core dependencies
- `cooler` — .cool file handling and validpairs-to-cool conversion
- `hic2cool` — .hic to .cool conversion
- `hic-straw` — .hic file reading
- `macs2` — peak calling for HiChIP-inferred peaks

**R (>=4.0):**
- `r-data.table`, `r-ggplot2`, `r-optparse`, `r-fdrtool` — FitHiChIP R dependencies
- `bioconductor-genomicranges` — genomic interval operations

**CLI tools:**
- `bedtools` — genomic interval intersection and annotation
- `samtools` — BAM/reference utilities

## Usage

```bash
bash run_pipeline.sh <config.conf>
```

If conda is not in your `PATH`, set `CONDA_SH`:

```bash
CONDA_SH=/path/to/conda/etc/profile.d/conda.sh bash run_pipeline.sh <config.conf>
```

## Configuration

Create a `.conf` file with the following variables.

### Required

| Variable | Description |
|---|---|
| `SAMPLE_NAME` | Sample identifier. Used for output directory and file naming. |
| `GENOME` | Reference genome: `hg19` or `hg38`. |
| `INPUT_TYPE` | Input file format: `hic`, `cool`, or `validpairs`. |
| `INPUT_FILES` | Space-separated list of input file paths. |
| `PEAK_SOURCE` | Peak calling mode: `chipseq` or `hichip_inferred`. |
| `OUTPUT_DIR` | Base output directory. Results go into `OUTPUT_DIR/SAMPLE_NAME/`. |

### Peak options

| Variable | Default | Description |
|---|---|---|
| `PEAK_FILES` | _(empty)_ | Space-separated ChIP-seq peak file paths. Required when `PEAK_SOURCE=chipseq`. Accepts BED or narrowPeak, plain or gzipped. |
| `PEAK_MERGE_STRATEGY` | `reproducible` | How to merge multiple peak files: `reproducible` (intersection) or `union`. |

### Replicate handling

| Variable | Default | Description |
|---|---|---|
| `MERGE_REPLICATES` | `false` | Set to `true` to merge multiple input files before running FitHiChIP. |

### FitHiChIP parameters

| Variable | Default | Description |
|---|---|---|
| `BINSIZE` | `5000` | Contact matrix resolution in bp. |
| `LOW_DIST` | `10000` | Minimum genomic distance (bp) for interactions. |
| `UPP_DIST` | `3000000` | Maximum genomic distance (bp) for interactions. |
| `QVALUE` | `0.1` | FDR threshold for significant interactions. |
| `BACKGROUND` | `loose` | Background model: `loose` (FitHiChIP-L, peak-to-all background) or `stringent` (FitHiChIP-S, peak-to-peak background). |
| `INT_TYPE` | `3` | Interaction type: `1` = peak-to-peak, `2` = peak-to-non-peak, `3` = peak-to-all. |
| `BIAS_TYPE` | `1` | Bias correction: `1` = coverage-based, `2` = ICE (Iterative Correction and Eigenvector decomposition). |
| `MERGE_INT` | `1` | Merge nearby significant interactions: `1` = yes (filtered), `0` = no (unfiltered). |

### Annotation parameters

| Variable | Default | Description |
|---|---|---|
| `TSS_WINDOW` | `2500` | Window size (bp) around TSS for promoter-interaction assignment. A loop anchor overlapping TSS +/- this window is considered promoter-associated. |

### Advanced

| Variable | Default | Description |
|---|---|---|
| `READ_LENGTH` | `75` | Read length in bp. Used by `PeakInferHiChIP.sh` to reconstruct read intervals from validpairs coordinates. |
| `HICPRO_DIR` | _(empty)_ | Path to HiC-Pro output directory containing `.DEPairs`, `.SCPairs`, `.REPairs`, and validpairs files. Used by `PeakInferHiChIP.sh` for peak calling. When provided, produces far more peaks than validpairs alone. Only relevant when `PEAK_SOURCE=hichip_inferred`. |
| `FITHICHIP_DIR` | _(auto)_ | Path to FitHiChIP installation. Defaults to `hichip-pipeline/share/FitHiChIP/`. |

## Pipeline Steps

### Step 1: Prepare input

Converts input files into the format FitHiChIP expects.

- **Single .hic** — passed directly to FitHiChIP.
- **Multiple .hic** — each converted to .cool via `hic2cool`, then merged with `cooler merge`.
- **Single/multiple .cool** — passed through or merged.
- **Validpairs** — kept for peak calling (step 2), then converted to .cool via `cooler cload pairs` for FitHiChIP.

### Step 2: Prepare peaks

- **`chipseq`** — normalizes provided peak files to 3-column BED. Multiple files are merged via intersection (reproducible) or union.
- **`hichip_inferred`** — runs FitHiChIP's `PeakInferHiChIP.sh`, which extracts pseudo-ChIP-seq reads from HiC-Pro output and calls peaks with MACS2. **Requires validpairs input.** The script uses four read categories from HiC-Pro:
  - **DE (Dangling End)** — read pairs where one mate failed to ligate, leaving an unjoined restriction fragment end
  - **SC (Self-Circle)** — read pairs mapping to the same restriction fragment in inward orientation, indicating the fragment circularized on itself
  - **RE (Religation)** — read pairs at re-ligated restriction site junctions without a valid long-range contact
  - **Cis <1kb validpairs** — valid pairs mapping to the same chromosome within 1kb, representing self-ligation events

  All four types are failed or short-range ligation products that behave like ChIP-seq reads (they reflect protein binding, not long-range contacts). For best results, provide the full HiC-Pro output directory containing `.DEPairs`, `.SCPairs`, and `.REPairs` files alongside validpairs.

### Step 3: Run FitHiChIP

Generates a FitHiChIP configuration from the template and runs `FitHiChIP_HiCPro.sh`. Outputs all interactions (not filtered by Q-value) for downstream annotation.

### Step 4: Build annotation

Parses the GENCODE GTF to generate annotation BED files (TSS, promoter, exon, TTS (Transcription Termination Site), gene body). Cached per genome in `reference/{genome}/annotation/` — only built once.

### Step 5: Annotate loops

Intersects loop anchors with TSS windows to identify promoter-associated interactions. Annotates the interacting bin with genomic feature priority: `promoter-TS > exon > TTS > intron > Intergenic`.

## Output

The final table is written to:

```
OUTPUT_DIR/SAMPLE_NAME/final_table/SAMPLE_NAME_promoter_HiChIP_interactions.tsv
```

Columns:

| # | Column | Description |
|---|---|---|
| 1 | TSS_Chr | Chromosome of the gene TSS |
| 2 | TSSs | TSS position (0-based) |
| 3 | GeneID | Ensembl gene ID |
| 4 | GeneName | Gene symbol |
| 5 | GeneType | Gene biotype (protein_coding, lncRNA, etc.) |
| 6 | Promoter_bin_Chr | Chromosome of the promoter-overlapping bin |
| 7 | Promoter_bin_Start | Start of the promoter-overlapping bin |
| 8 | Promoter_bin_End | End of the promoter-overlapping bin |
| 9 | Interacting_bin_Chr | Chromosome of the interacting bin |
| 10 | Interacting_bin_Start | Start of the interacting bin |
| 11 | Interacting_bin_End | End of the interacting bin |
| 12 | Annotation_of_bin | Genomic feature of the interacting bin (promoter-TS, exon, TTS, intron, Intergenic) |
| 13 | {Sample}_Raw_contact | Raw contact count |
| 14 | {Sample}_Q_value | FDR-corrected Q-value |

## Example Configs

### With ChIP-seq peaks

```bash
SAMPLE_NAME="MySample"
GENOME="hg19"

INPUT_TYPE="hic"
INPUT_FILES="/path/to/rep1.hic /path/to/rep2.hic"
MERGE_REPLICATES="true"

PEAK_SOURCE="chipseq"
PEAK_FILES="/path/to/rep1_peaks.bed /path/to/rep2_peaks.bed"
PEAK_MERGE_STRATEGY="reproducible"

OUTPUT_DIR="/path/to/output"
```

### With HiChIP-inferred peaks (full HiC-Pro output)

```bash
SAMPLE_NAME="MySample"
GENOME="hg38"

INPUT_TYPE="validpairs"
INPUT_FILES="/path/to/sample.allValidPairs"
MERGE_REPLICATES="false"

PEAK_SOURCE="hichip_inferred"
HICPRO_DIR="/path/to/hicpro_output/bowtie_results/bwt2"
READ_LENGTH=75

OUTPUT_DIR="/path/to/output"
```

### With HiChIP-inferred peaks (validpairs only)

```bash
SAMPLE_NAME="MySample"
GENOME="hg38"

INPUT_TYPE="validpairs"
INPUT_FILES="/path/to/sample.allValidPairs"
MERGE_REPLICATES="false"

PEAK_SOURCE="hichip_inferred"
READ_LENGTH=75

OUTPUT_DIR="/path/to/output"
```

Note: without `HICPRO_DIR`, only cis <1kb self-ligation reads from validpairs are used for peak calling, which yields significantly fewer peaks.

## Notes

- `hichip_inferred` peak calling requires validpairs input. It will error if only .hic or .cool files are provided.
- `PeakInferHiChIP.sh` is designed to use DE/SC/RE reads (see Step 2 above) from a full HiC-Pro run. With validpairs only, peak yield will be low since only cis <1kb self-ligation reads are used.
- Multiple .hic files are always converted to .cool and merged, regardless of `MERGE_REPLICATES`, because FitHiChIP cannot accept multiple .hic files directly.
- The final table includes **all** loops (significant and non-significant). Filter on `q_value` for significant interactions.
