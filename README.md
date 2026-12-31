# ont-cdna-pipeline

A Snakemake pipeline for Oxford Nanopore PCR-cDNA barcoding data (SQK-PCB114-24) with UMI-based PCR duplicate removal, built for low-input RNA such as plasma extracellular-vesicle (EV) RNA. 

It takes raw pod5 files or basecalled BAMs and produces, per biological sample:

- deduplicated, spliced genome alignments (one read per original RNA molecule)
- gene and transcript counts in unique molecules (IsoQuant), including novel isoforms
- novel transcript discovery with a second tool (bambu)
- isoform detection at equal sequencing depth, so samples of different sizes can be compared fairly
- gene body coverage (5′→3′), RNA type composition, read-length and duplication QC
- differential expression (PyDESeq2) at gene and transcript level, with annotated tables and figures (volcano, MA, PCA, heatmap), and differential transcript usage (DRIMSeq + stageR) when groups are defined
- RNA variants (longcallR) and which isoforms carry each allele
- an HTML QC report and interactive figures that build up as the run progresses

```mermaid
flowchart LR
    A[pod5 or BAM] --> B[basecall + UMI extraction<br/>dorado]
    B --> C[orient + filter<br/>Q, length, primers]
    C --> D[splice alignment<br/>minimap2]
    D --> E[gene assignment<br/>featureCounts]
    E --> F[UMI dedup<br/>directional, edit distance]
    F --> G[pool libraries<br/>per sample]
    G --> H[IsoQuant]
    G --> I[bambu]
    G --> J[longcallR]
    G --> K[RSeQC gene body]
    H --> L[tables, equal depth,<br/>DE, DTU]
    I --> M[novel transcripts]
    J --> N[allele by isoform]
    L & M & K & N --> O[data_vis/<br/>QC report + figures]
```

**Full documentation: [docs/pipeline_guide.md](docs/pipeline_guide.md)**: every step, the sample sheet, all settings, every output file, troubleshooting and a methods paragraph.

---

## Quick start

### 1. Install (once per machine)

Needs Linux x86_64, [Miniforge](https://github.com/conda-forge/miniforge) (conda/mamba) and, for basecalling, an NVIDIA GPU.

```bash
git clone https://github.com/slang314/ont-cdna-pipeline.git
cd ont-cdna-pipeline
./setup.sh                         # creates 6 conda environments, downloads dorado 2.2.0 into tools/
```

Edit `config/config.yaml` so `fasta`, `gtf` and `refdir` point to your GRCh38 genome and GENCODE annotation (gzipped is fine). The genome index is built once in `refdir` and reused by every run.

### 2. Write a sample sheet

One row per library (one barcode on one flow cell). Only `library` and `path` are required; every other column is kept as metadata.

```csv
library,path,bio_sample,barcode_primer
S1,/data/run1/bam_rebasecalled_hac/barcode09.bam,sampleA,bp09
S2,/data/run1/bam_rebasecalled_hac/barcode10.bam,sampleB,bp10
```

> **Reserved column names:** `library`, `path`, `sample`, `condition` and `barcode` have special meanings (see the [guide](docs/pipeline_guide.md#3-the-sample-sheet)). In particular, a column called `barcode` tells the pipeline to basecall from pod5. If you're just recording which barcode primer was used, call the column `barcode_primer`.

### 3. Run

```bash
./cdna-pipeline samples.csv -o results/ -n                    # dry run: checks the sheet and lists the jobs
nohup ./cdna-pipeline samples.csv -o results/ --cores 4 > run.log 2>&1 &
./cdna-progress samples.csv -o results/ --watch 60            # live progress
```

### 4. Look at the results

Open `results/data_vis/figures_all_in_one.html` (all figures, one portable file) and `results/data_vis/qc_report.html` in a browser. The tables behind them are in `results/data_vis/` and are described in `results/data_vis/README.txt`.

---

## Repository layout

```
cdna-pipeline        launcher (runs workflow/launch.py inside the cdna-core environment)
cdna-progress        progress viewer
setup.sh             environment + dorado installer
config/config.yaml   default settings (paths, model, thresholds, threads)
envs/                conda environment definitions (core, isoquant, bambu, dtu, rseqc, variants)
workflow/Snakefile   all pipeline rules
workflow/launch.py   command-line interface; validates the sample sheet, then calls Snakemake
workflow/scripts/    one script per step (see the guide)
tests/               unit tests (sample sheet, UMI clustering, barcode split) and a read simulator
docs/                documentation
```

Data, results, references and `tools/` are never committed: `.gitignore` excludes BAM, pod5, FASTQ, tables, figures and logs.

## Tests

```bash
conda activate cdna-core
pytest tests/
```

## Status

Validated with IsoQuant 3.13.1 (IsoQuant 4 changed its command line and outputs and isn't supported yet) and dorado 2.2.0.
