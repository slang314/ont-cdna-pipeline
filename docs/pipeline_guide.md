# ont-cdna-pipeline: full guide

This guide explains what the pipeline does at every step, why it does it that way, how to set it up and run it, what every output file contains, and what to do when something goes wrong. It's written for people running and interpreting the analysis, and it ends with a methods paragraph you can adapt for a paper.

**Contents**

1. [What the pipeline is for](#1-what-the-pipeline-is-for)
2. [Installation](#2-installation)
3. [The sample sheet](#3-the-sample-sheet)
4. [Getting reads in: the three input routes](#4-getting-reads-in-the-three-input-routes)
5. [Step by step: what happens to the reads](#5-step-by-step-what-happens-to-the-reads)
6. [Running the pipeline](#6-running-the-pipeline)
7. [Settings reference](#7-settings-reference)
8. [Output reference](#8-output-reference)
9. [Reading the results for common study questions](#9-reading-the-results-for-common-study-questions)
10. [Troubleshooting](#10-troubleshooting)
11. [Methods paragraph](#11-methods-paragraph)

---

## 1. What the pipeline is for

The SQK-PCB114-24 kit (cDNA-PCR Barcoding Kit 24 V14) makes full-length cDNA by reverse transcription with strand switching, then amplifies it by PCR with barcoded primers so up to 24 samples share a flow cell. Two features of low-input EV samples shape the whole design:

- **Low input means heavy PCR.** Plasma EV RNA and other low-input samples need many PCR cycles, so a large fraction of reads are copies of the same original molecule. Counting reads would overstate abundance and skew comparisons. The kit's primers put a **unique molecular identifier (UMI)** on every cDNA molecule before PCR, so the pipeline collapses reads that share a UMI and locus into one **molecule**. Almost every count this pipeline reports is a count of unique molecules, not reads.
- **EV RNA is short, fragmented and mitochondria-rich.** Settings that suit long cellular mRNA (long minimum read length, aggressive minimap2 memory shortcuts) would throw EV reads away. Defaults here are chosen to keep short reads, and summaries separate chrM from nuclear genes.

What you get back, in plain terms: for each biological sample, how many molecules came from each gene and each isoform (known and novel), how complete those molecules are along the transcript, how samples compare at equal depth, whether groups differ (if you define groups), and a set of QC figures that show where reads were lost.

### Vocabulary used throughout

| Term | Meaning here |
|---|---|
| **run** | One flow cell run (one MinKNOW output folder) |
| **library** | One RT/PCR reaction with one barcode, i.e. one tube. The unit of UMI deduplication |
| **sample** (biological sample) | The biological unit, e.g. a patient's plasma. Libraries of the same sample are pooled after deduplication |
| **read** | One sequenced strand from the flow cell |
| **molecule** | One original cDNA molecule after collapsing PCR duplicates by UMI |
| **UMI** | The random sequence in the kit primer, written by dorado to the `RX` BAM tag |
| **TS tag** | dorado's call of which strand the cDNA is on (`+` or `-`) |

---

## 2. Installation

### Requirements

- Linux x86_64. The default settings assume a workstation with about 20 cores, 128 GB RAM and an NVIDIA GPU with 16 GB of memory.
- [Miniforge](https://github.com/conda-forge/miniforge) at `~/miniforge3` (or `CONDA_EXE` pointing to your conda).
- An NVIDIA GPU with working drivers for basecalling (check with `nvidia-smi`). Everything after basecalling runs on the CPU.
- Disk: the decompressed genome plus minimap2 index take about 10 GB in `refdir`. Each run's results folder holds several copies of the reads (FASTQ, aligned, deduplicated and sample BAMs), so allow a few times the size of the input BAMs.
- RAM: building the genome index needs about 30–40 GB once. Alignment uses about 30 GB per library, and IsoQuant and bambu about 40 GB each.

### Setup

```bash
git clone https://github.com/slang314/ont-cdna-pipeline.git
cd ont-cdna-pipeline
./setup.sh
```

`setup.sh` does two things:

1. Creates six conda environments from `envs/` (it skips any that already exist):

   | Environment | Contents | Used for |
   |---|---|---|
   | `cdna-core` | Python 3.12, Snakemake 9, minimap2, samtools, subread (featureCounts), pysam, rapidfuzz, pod5, PyDESeq2, plotly, pytest | Most steps and the launcher itself |
   | `cdna-isoquant` | IsoQuant **3.13.1** (pinned) | Isoform assignment and discovery |
   | `cdna-bambu` | bambu (Bioconductor) | Second novel-transcript caller |
   | `cdna-dtu` | DRIMSeq, stageR | Differential transcript usage |
   | `cdna-rseqc` | RSeQC | Gene body coverage |
   | `cdna-variants` | longcallR, bcftools | RNA variant calling |

2. Downloads **dorado 2.2.0** into `tools/` and links it as `tools/dorado`. This is the pipeline's own copy; any system-wide `dorado` is left alone. Basecalling models are downloaded on first use into `tools/models/`.

It ends with `setup finished, fail=0`. If any line says `[FAIL]`, re-run `./setup.sh`; it only retries what failed.

### Reference files

Set these in `config/config.yaml` (or in your own settings file, see [section 7](#7-settings-reference)):

```yaml
fasta: /path/to/references/GRCh38.primary_assembly.genome.fa.gz
gtf:   /path/to/references/gencode.v50.annotation.gtf.gz
refdir: /path/to/references/built
```

Use GENCODE: several steps rely on GENCODE attributes (`gene_type`, `gene_name`, the `Ensembl_canonical` tag and `chrM` naming). Files may be gzipped. On the first run the pipeline decompresses them into `refdir`, builds a `samtools faidx` index, a junction BED from the annotation, and a splice-aware minimap2 index (`genome.splice.mmi`). Every later run reuses them.

### Keeping it up to date

```bash
cd ~/ont-cdna-pipeline
git pull
```

After an update, re-run finished analyses with `--keep-finished` (see [section 6](#6-running-the-pipeline)) so that steps whose code changed don't all rerun from scratch.

---

## 3. The sample sheet

A CSV file with a header row. Each row is one library on one run. Blank rows are ignored.

### Columns with special meaning

| Column | Required | Meaning |
|---|---|---|
| `library` | **yes** | Name of the RT/PCR reaction (the tube). Rows that share a `library` are the **same tube sequenced more than once** and are merged **before** UMI deduplication, so a molecule seen on two flow cells counts once. |
| `path` | **yes** | Where the reads are: a `.bam` file, a folder of `.bam` files, or a folder of `.pod5` files. Relative paths are resolved from the sample sheet's folder; `~` is allowed. |
| `sample` | no | The biological unit. Libraries that share a `sample` are technical replicates and are pooled **after** deduplication. Defaults to the `library` name, so each library is its own sample. |
| `condition` | no | The group for differential expression and DTU (e.g. `plasma` / `tissue`). Any number of levels. Leave it blank or leave the column out if you don't want group tests. |
| `barcode` | no | **Only use this to basecall from pod5.** With a barcode, `path` must be the run's pod5 folder; the pipeline basecalls the whole run once and keeps this barcode's reads. Accepts `barcode05`, `BC05`, `05` or `5` (1–96). Anything else, such as `bp09`, is an error. |

Every **other** column (`bio_sample`, `batch`, `elution`, `pcr_cycles`, `rna_input_ng`, `barcode_primer` …) is carried through as sample metadata and can be used as a covariate in differential expression (setting `covariates`).

### Naming rules

- `library` and `sample` names must start with a letter or digit and contain only letters, digits, `_`, `.` and `-`. No spaces.
- Every sequencing unit you want to keep separate needs its own `library` name. If two attempts of the same patient both use `S1`, they're merged before deduplication and you can no longer compare them. Add a suffix: `S1_run1`, `S1_run2`.
- Don't use `sample` as the column for your patient ID unless you **want** libraries pooled by patient. For per-library results with the patient recorded as metadata, use `bio_sample`.
- A library can't belong to two samples, and a sample can't have two different `condition` values. Other metadata columns that differ between a sample's libraries are recorded as `mixed`.

### Validation

The sheet is checked before anything runs. The launcher (and a dry run) stops with a message such as:

```
samplesheet error: line 2: barcode 'bp17' not understood; use e.g. barcode05
samplesheet error: line 4: path not found, or not a directory/.bam: /path/...
samplesheet error: line 3: library S1 assigned to two samples
samplesheet error: /data/run contains both pod5 and bam files; point at one kind
samplesheet error: line 5: path listed twice: ...
```

A successful check prints the number of libraries and samples and the conditions found, e.g.

```
8 libraries, 8 biological samples
  condition (none): n=8  S1_run1, S2_run1, ...
```

### Example: per-barcode BAMs from manual rebasecalling

```csv
library,path,bio_sample,sample_no,barcode_primer
S1_run1,/var/lib/minknow/data/.../bam_rebasecalled_hac/barcode09.bam,sampleA,S1,bp09
S2_run1,/var/lib/minknow/data/.../bam_rebasecalled_hac/barcode10.bam,sampleB,S2,bp10
```

Easy to write with a heredoc, so the long run path is typed once:

```bash
OUT=/var/lib/minknow/data/<experiment>/<sample_id>/<run_folder>/bam_rebasecalled_hac
mkdir -p ~/cdna_runs/my_run
cat > ~/cdna_runs/my_run/samples.csv <<EOF
library,path,bio_sample,sample_no,barcode_primer,batch,elution
S1_run1,$OUT/barcode09.bam,sampleA,S1,bp09,run1,water
S2_run1,$OUT/barcode10.bam,sampleB,S2,bp10,run1,water
EOF
# check every path exists
tail -n +2 ~/cdna_runs/my_run/samples.csv | cut -d, -f2 | xargs ls -lh
```

### Example: basecall barcoded runs from pod5 inside the pipeline

```csv
library,path,barcode,sample,condition
cells_r1,/var/lib/minknow/data/<experiment>/<run_folder>/pod5_pass,barcode01,cellline1,cell_line
tissue_r1,/var/lib/minknow/data/<experiment>/<run_folder>/pod5_pass,barcode04,tissue1,tissue
```

Several rows may point to the same pod5 folder; that folder is basecalled only once.

### Example: one patient across two runs, with groups

```csv
library,path,sample,condition,batch
P01_run1,/data/run1/barcode05.bam,P01,plasma,1
P01_run2,/data/run2/barcode05.bam,P01,plasma,2
```

`P01_run1` and `P01_run2` are deduplicated separately, then pooled into sample `P01`. To instead merge them before deduplication (the same tube on two flow cells), give both rows the same `library`.

---

## 4. Getting reads in: the three input routes

The pipeline needs reads that have been basecalled **with UMI extraction**: dorado must have removed the kit primers and written the UMI to `RX` and the strand to `TS`. How it gets there depends on what `path` points to.

```mermaid
flowchart TD
    P[path in sample sheet] -->|.bam file or folder of .bam| B{BAM has TS/RX tags?}
    B -->|yes| OK[used as is<br/>symlinked into trimmed/]
    B -->|no| T[dorado trim --kit SQK-PCB114-24]
    P -->|pod5 folder + barcode column| R[dorado basecaller --kit-name --trim all<br/>whole run, once] --> S[split by barcode<br/>BC tag] --> OK
    P -->|pod5 folder, no barcode| N[dorado basecaller --no-trim] --> T
    T --> OK2[trimmed/]
```

### Route A: BAMs you basecalled yourself (recommended)

MinKNOW already sorts pod5 files into `pod5_pass/barcodeNN/` folders, so the simplest route is to basecall each barcode folder into its own BAM, then point the sample sheet at those BAMs. Use **one model and one dorado version for every run in a project**, so batches are comparable.

```bash
RUN=/var/lib/minknow/data/<experiment>/<sample_id>/<run_folder>
OUT=$RUN/bam_rebasecalled_hac
mkdir -p $OUT ~/dorado_models

for d in $RUN/pod5_pass/barcode{09..16}/; do        # only the barcodes you used
  bc=$(basename $d); echo "$(date +%H:%M) $bc"
  CUDA_VISIBLE_DEVICES=0 dorado basecaller hac@v5.2.0 "$d" -r -x cuda:0 \
    --kit-name SQK-PCB114-24 --trim all --estimate-poly-a \
    --models-directory ~/dorado_models > $OUT/$bc.bam.partial 2> $OUT/$bc.log \
    && mv $OUT/$bc.bam.partial $OUT/$bc.bam || break
done
```

Notes:

- `--kit-name SQK-PCB114-24 --trim all` is what writes `RX` (UMI) and `TS` (strand). Don't use `--no-trim` here.
- `--estimate-poly-a` adds poly(A) tail length (`pt` tag), which the pipeline carries along.
- The `.partial` → `.bam` rename means a crashed barcode never leaves a complete-looking file, and `|| break` stops the loop at the first failure.
- `barcode{09..16}` limits the loop to your barcodes. `barcode*/` would also basecall any stray barcode folders MinKNOW created from a few misassigned reads.
- `/var/lib/minknow/data` may be owned by the `minknow` user. If `mkdir` fails with "permission denied", write the BAMs under your home folder instead.
- Run long loops with `nohup` (save the loop as a script, then `nohup bash script.sh > script.log 2>&1 &`) so they survive closing the terminal.
- `dorado` on the PATH may be a different version from the pipeline's `tools/dorado` (2.2.0). Check with `dorado --version` and use the same one for every run; to use the pipeline's copy, replace `dorado` with `~/ont-cdna-pipeline/tools/dorado`.

Check the first BAM before the loop finishes:

```bash
samtools view $OUT/barcode09.bam | head -1000 | grep -c "RX:Z"   # reads with a UMI: should be hundreds
samtools view $OUT/barcode09.bam | head -1000 | grep -c "TS:A"   # reads with a strand call: should be hundreds
samtools view -H $OUT/barcode09.bam | grep -E '^@(RG|PG)'       # model and dorado version
```

The `trim` step detects the tags and simply links the BAM in (log: `already trimmed (… tagged)`).

### Route B: pod5 with a `barcode` column (pipeline basecalls)

Point `path` at the run's pod5 folder and fill in `barcode`. The pipeline:

1. gives the folder a stable run name (its readable name plus a short hash of the full path);
2. basecalls the **whole folder once** with `--kit-name <kit> --trim all --estimate-poly-a` into `basecalled_runs/<run>.bam` (rule `basecall_run`);
3. splits it into `demux/<run>/<barcode>.bam` using dorado's `BC` tag (falling back to the read group), and writes a count of **every** barcode seen, including `unclassified` and barcodes not in your sheet, to `demux/<run>.counts.tsv` and `qc/demux.tsv` (rule `split_run`). If a barcode in your sheet gets zero reads, the step fails with a message to check the barcode column and the kit.

Basecalling is resumable: if it's interrupted, the next run continues from the `.partial` file with `--resume-from`. Basecalled BAMs are marked protected (read-only) so they aren't deleted by accident.

### Route C: pod5 without a barcode

For a non-multiplexed run, or a pod5 folder holding a single sample. The pipeline basecalls with `--no-trim` (rule `basecall`), then `dorado trim --kit <kit>` extracts the UMIs (rule `trim`). Dorado's documentation describes in-line trimming (routes A and B) for this kit, so prefer those when you can.

### BAMs from MinKNOW live basecalling

These work if MinKNOW wrote `RX`/`TS` tags. If MinKNOW's barcode trimming was on but no UMI tags were written, the UMIs are already gone and can't be recovered. If trimming was off, `dorado trim` extracts them. Check with the `grep -c` commands above. The recommended practice is to rebasecall every run from pod5 with one model.

---

## 5. Step by step: what happens to the reads

The rules are in `workflow/Snakefile`; each calls a script in `workflow/scripts/`. Snakemake runs them in dependency order, in parallel where it can.

### 5.1 Reference preparation: `reference`, `index`

Once per `refdir`. Decompresses the genome and annotation, indexes the FASTA, converts the GTF to a junction BED (`paftools.js gff2bed`), and builds a splice-aware minimap2 index with `-I 16G`, so the whole genome sits in one index part (best alignments; about 30 GB RAM to build).

### 5.2 Basecalling and demultiplexing: `basecall_run`, `split_run`, `demux_summary`, `basecall`

Only for pod5 inputs; see [section 4](#4-getting-reads-in-the-three-input-routes). Settings: `model`, `kit`, `device` (e.g. `cuda:0`), `dorado_batchsize`. If `CUDA_VISIBLE_DEVICES` is set but **empty**, which hides every GPU and makes dorado silently fall back to the CPU, the rule unsets it.

### 5.3 Primer trimming and UMI extraction: `trim` (`ensure_trimmed.py`)

Looks at the first 5,000 reads of each input BAM. If any carry `TS` or `RX`, the BAM is already trimmed and is linked into `trimmed/`. Otherwise `dorado trim -k <kit>` is run.

### 5.4 Orientation and read filtering: `orient` (`orient_reads.py`)

All trimmed BAMs of one library are read together and written as one transcript-strand FASTQ (`fastq/<library>.fastq.gz`). For each primary read, in this order:

| Check | Outcome counted as |
|---|---|
| read ID already seen (e.g. the same read in two input files) | `duplicate_read_id` |
| shorter than `min_len` (default 100 nt) | `too_short` |
| mean quality (dorado `qs` tag) below `min_q` (default 10) | `low_quality` |
| no `TS` tag: dorado found no recognisable cDNA primers, so the strand is unknown | `no_primers_unoriented` |
| otherwise | `kept` (split into `forward` / `reverse`) |

Reverse-strand reads (`TS:A:-`) are reverse-complemented, so every kept read is in **transcript orientation**. The UMI (`RX`) and poly(A) length (`pt`) are carried into the FASTQ header as SAM tags. Counts, including UMI length distribution, go to `qc/<library>.orient.json`. The step fails with an explanation if no read survives.

### 5.5 Spliced alignment: `align`

```
minimap2 -ax splice -uf -y --secondary=no --junc-bed junctions.bed ...
```

- `-uf`: reads are already in transcript orientation, so only the forward transcript strand is considered for splice motifs.
- `-y`: copies the FASTQ header tags (`RX`, `pt`) into the BAM.
- `--junc-bed`: annotated junctions guide alignment of short exons.
- `--secondary=no`: one alignment per read (plus supplementary for chimeras).
- `cap_sw_mem` stays at the minimap2 default. **Don't** add `-s`/`-m` to save memory: they discard short EV reads.

Output: `aligned/<library>.bam` (sorted, indexed).

### 5.6 Gene assignment: `assign_gene` (featureCounts)

```
featureCounts -L -s 1 --primary -O --largestOverlap -t exon -g gene_id -R CORE
```

Assigns each primary alignment to at most one gene (stranded, long-read mode; with overlapping genes, the one with the largest overlap wins). The per-read assignments (`assigned/<library>.bam.featureCounts`) are used **only to group reads for deduplication**. The final counts come from IsoQuant.

### 5.7 UMI deduplication: `dedup` (`dedup.py`, `umi_cluster.py`)

This is the core of the pipeline. For each library:

1. **Group reads by locus.** Reads with a featureCounts gene are grouped by gene, not by exact start position, because nanopore cDNA read ends are ragged and the same molecule's PCR copies don't start at the same base. Reads with no gene are grouped into strand-specific bundles of overlapping alignments (`locus1`, `locus2`, …).
2. **Cluster UMIs within each group.** Directional clustering as in UMI-tools (Smith et al. 2017): UMI *a* absorbs UMI *b* when their **Levenshtein (edit) distance** is ≤ `umi_threshold` (default 2) and count(*a*) ≥ 2 × count(*b*) − 1. UMI-tools itself uses Hamming distance, which requires equal-length UMIs; nanopore indels make UMI lengths vary, so edit distance is used instead. (The unit tests check this gives the same clusters as UMI-tools on fixed-length UMIs and recovers the true molecule number with indels.)
3. **Keep one read per cluster:** the read with the most aligned bases (ties: higher mapping quality). It's tagged with `BX` (the cluster's most abundant UMI), `fs` (family size: reads collapsed into it) and `GX` (gene).
4. **Reads with no UMI** are dropped by default (`missing_umi: drop`), because they can't be deduplicated. `missing_umi: keep` keeps each one as its own molecule.

Output: `dedup/<library>.bam` and `qc/<library>.dedup.json` (counts, duplication rate, family size histogram).

**Duplication rate** = 1 − unique molecules ÷ mapped reads with a UMI.

### 5.8 Pool libraries into samples: `pool_sample`

`samtools merge` of every deduplicated library that shares a `sample` → `samples/<sample>.bam`. Everything downstream works on these per-sample molecule BAMs.

### 5.9 Read funnel: `funnel`

`qc/read_funnel.tsv`: one row per library, following reads from input to unique molecules (column definitions in [section 8](#8-output-reference)).

### 5.10 Isoform assignment and discovery: `isoquant`

IsoQuant 3.13.1 on all sample BAMs together:

```
isoquant --data_type nanopore --stranded forward --complete_genedb --sqanti_output
         --large_output read_assignments read2transcripts --labels <samples> ...
```

Each molecule is assigned to a known transcript where its intron chain fits, and IsoQuant builds novel transcript models from molecules that don't match. Outputs gene and transcript counts per sample (in molecules, because the inputs are deduplicated) and a SQANTI-style structural category for each novel model.

### 5.11 Second discovery method: `bambu`, `bambu_novel`

bambu (stranded, on the same deduplicated sample BAMs) gives an independent set of novel transcripts and counts. `bambu_novel` extracts the novel ones with gene name, locus and per-sample counts. Turn off with `run_bambu: false`. Transcripts found by both IsoQuant and bambu are the most trustworthy novel candidates.

### 5.12 Count tables and isoform presence: `tables` (`make_tables.py`)

Turns IsoQuant's output into clean tables (one column per sample): gene counts, transcript counts (known + novel), a DTU input table, gene counts with name/type/chromosome, and the **isoform presence table**: for every transcript, whether it's known or novel, its structural category, in how many samples it's present (≥ `isoform_min_count` molecules, default 2), and which ones (`all_samples`, `recurrent`, `single_sample`).

Novel **spliced chrM** models are flagged `chrM_novel_likely_artefact`. Mitochondrial transcripts aren't spliced, so these are almost always mtDNA deletions or alignment gaps.

### 5.13 Detection at equal depth: `equal_depth` (`equal_depth.py`)

How many genes and isoforms you detect depends on how many molecules you sequenced. To compare samples fairly, each sample is randomly subsampled to the same number of molecules (`equal_depth`; default 0 = the smallest sample that has at least `min_library` molecules), repeated `equal_depth_reps` times (default 10). Samples smaller than the target are left out of the equal-depth comparison and listed in the log.

Each molecule is counted exactly the way IsoQuant counts it (one transcript model, or one consistent gene). Outputs:

- `equal_depth_summary.tsv`: genes, known and novel transcripts detected per sample, all molecules vs equal depth (mean, min, max over draws)
- `isoform_presence_equal_depth.tsv`: for each transcript and sample, the fraction of draws in which it's present. "Present" = in at least half the draws.

DE and DTU **don't** use subsampling; they model depth themselves.

### 5.14 Gene body coverage: `genebody_bed`, `genebody`, `genebody_table`

RSeQC `geneBody_coverage.py` on each sample, over one transcript per gene (the GENCODE `Ensembl_canonical`) for nuclear genes with ≥ `genebody_min_count` molecules summed over samples (default 10). Using the same transcript set for every sample keeps curves comparable; chrM is excluded because its polycistronic transcription would dominate. Shows whether molecules cover transcripts end to end or are biased to the 3′ end (degradation, fragmentation).

### 5.15 Differential expression: `de` (`run_de.py`)

PyDESeq2 at gene and transcript level, for **every pair** of `condition` levels. Runs only when the sheet has a `condition` column. Safeguards, each recorded in `status.tsv` instead of failing:

- samples with fewer than `min_library` assigned molecules are excluded;
- conditions with fewer than `min_reps` biological samples (default 3) aren't tested;
- features need ≥ 10 molecules in at least as many samples as the smallest group, and at least 50 features must pass;
- covariates (`covariates: "batch,elution"`) are added to the design; numeric ones are standardised. If condition is confounded with a covariate (design not full rank), the test is skipped with that reason.

Size factors use `poscounts` (robust to the many zeros of low-input data). Also writes log2 CPM for every sample (`log2_cpm.tsv.gz`).

**Annotated tables and figures: `de_report` (`de_report.py`).** For every tested comparison, at both levels:

- `<test>_vs_<ref>.annotated.tsv` adds gene symbol, full gene name, gene type and chromosome. The transcript table also has the transcript name, known/novel status, structural category, chrM artefact flag, the number of samples it's present in, and the log2FC and adjusted p-value of its **whole gene** in the same comparison.
- `figures/` holds a volcano plot, MA plot, sample PCA, heatmap (up to 40 features) and per-sample values of the top 12 features. Transcripts also get **transcript change vs whole-gene change**, which picks out transcripts that change while their gene doesn't.

Coloured features have adjusted p < `alpha` and |log2FC| ≥ `de_min_lfc`; this affects the figures only, and the tables list every tested feature. With fewer than 5 significant features the heatmap shows the lowest p-values instead and says so in its title. Novel spliced chrM models stay in the table but are left out of the figures.

Symbols and types come from your GTF. Full names come from the [HGNC](https://www.genenames.org) complete set, downloaded once into `refdir`. Without internet the `description` column is empty and everything else still works; delete that file to refresh the names.

### 5.16 Differential transcript usage: `dtu` (`run_dtu.R`)

DRIMSeq + stageR (the Love, Soneson & Patro 2018 workflow) for every pair of conditions: does the **proportion** of a gene's isoforms change between groups? Filters: transcripts with ≥ 5 molecules and ≥ 10% of their gene in the smallest group's number of samples; genes with ≥ 10 molecules in every sample; at least 10 genes must pass. stageR controls the error rate at gene level first, then transcript level. Same `condition`/`min_reps` rules as DE.

### 5.17 RNA variants: `longcallr`, `allele_by_isoform`

longcallR (`ont-cdna` preset) calls SNVs from each sample's deduplicated molecules, so depth is in **unique molecules** (`variant_min_depth`, default 10; `variant_min_read_len`, default 200 instead of longcallR's 500, which is too long for EV RNA). `allele_by_isoform.py` then counts, for every SNP, how many molecules carry the reference or alternative allele **per isoform**, using IsoQuant's unique assignments (others are grouped per gene as `ambiguous`, `inconsistent` or `unassigned`). Without matched DNA these are RNA variants, not classified as germline or somatic. Turn off with `run_variants: false`.

### 5.18 Figures and report: `qc_data`, `vis_stage`, `data_vis`

Figures are drawn in stages as their data arrives, so you can look at read fates while IsoQuant is still running:

| Stage | Waits for | Adds |
|---|---|---|
| 1 reads | read funnel | read fates, duplication vs depth |
| 2 expression | IsoQuant, QC data | molecule length, RNA types, top nuclear genes, detection, sample correlation, IsoQuant discovery |
| 3 coverage | gene body, equal depth | gene body coverage, detection at equal depth |
| 4 bambu | bambu novel table | bambu known/novel, top 20 novel transcripts |
| final | everything (DE, DTU, variants) | DE figures, refreshed copies and README |

Each stage copies the key tables into `data_vis/` and redraws `qc_report.html` and the plotly figures. One broken figure doesn't stop the others; it's listed as skipped in the log.

---

## 6. Running the pipeline

### Commands

```bash
cd ~/ont-cdna-pipeline
./cdna-pipeline SAMPLESHEET -o OUTDIR [options]
```

| Option | Meaning |
|---|---|
| `-o, --outdir` | Results folder (created if needed). One folder per analysis. |
| `-n, --dry-run` | Validate the sheet and show what would run, without running it. **Always do this first.** |
| `--cores N` | Total CPU cores Snakemake may use at once (default 16). |
| `--mem-mb N` | Total memory budget for scheduling (default 100000). |
| `--config FILE.yaml` | Settings that override `config/config.yaml`. |
| `--set KEY=VALUE ...` | Override single settings, e.g. `--set model=sup@v5.2.0 run_variants=false`. |
| `--targets FILE ...` | Stop once these outputs exist, e.g. `--targets qc/demux.tsv` (test basecalling only) or `qc/read_funnel.tsv`. |
| `--keep-finished` | After `git pull`, rerun a finished step only if its **input files** changed, not because its code changed. |
| `--stop-on-error` | Stop at the first failed step. By default, steps that don't depend on the failure keep running. |
| `--unlock` | Clear Snakemake's lock after an interrupted run, then run again without it. |

The launcher always resumes: finished steps are kept, and incomplete outputs are redone.

### Recommended workflow on a workstation

1. Write the sheet and a settings file in a folder per analysis, e.g. `~/cdna_runs/my_run/`.
2. Make sure basecalling for those BAMs has finished and nothing else heavy is running:
   ```bash
   pgrep -af "dorado basecaller|snakemake|isoquant|run_bambu" || echo "all clear"
   ```
3. Dry run:
   ```bash
   ./cdna-pipeline ~/cdna_runs/my_run/samples.csv -o ~/cdna_runs/my_run/full \
       --config ~/cdna_runs/my_run/settings.yaml -n 2>&1 | tail -4
   ```
   It should end with `N libraries, N biological samples` and your sample names.
4. Start it in the background so it survives closing the terminal:
   ```bash
   nohup ./cdna-pipeline ~/cdna_runs/my_run/samples.csv -o ~/cdna_runs/my_run/full \
       --config ~/cdna_runs/my_run/settings.yaml --cores 4 \
       > ~/cdna_runs/my_run/full.run.log 2>&1 &
   sleep 20; tail -5 ~/cdna_runs/my_run/full.run.log
   ```
5. Watch progress:
   ```bash
   ./cdna-progress ~/cdna_runs/my_run/samples.csv -o ~/cdna_runs/my_run/full --watch 60
   ```

A conservative settings file that keeps the machine quiet (4 threads per step) and skips variant calling:

```yaml
# ~/cdna_runs/my_run/settings.yaml
run_variants: false
threads:
  basecall: 4
  trim: 4
  index: 4
  align: 4
  dedup: 4
  isoquant: 4
  bambu: 4
  longcallr: 4
```

With `--cores 4` one step runs at a time. Raising `--cores` (e.g. 12 overnight) lets several libraries align at once, which is several times faster for the per-library steps.

### Progress viewer

`cdna-progress SAMPLESHEET -o OUTDIR [--watch SECONDS]` shows:

- for pod5 inputs, a basecalling bar per run (reads written vs reads in the pod5 files) with an estimated time left;
- a table of steps per library (`done`, `running`, `-`), with "running" read from the **current** run's Snakemake log so it isn't fooled by leftovers from an interrupted run;
- an overall bar (steps done of total) and state (`running`, `finished`, `stopped (not running)`, or `FAILED - see <log>`).

### Stopping a run

Stopping Snakemake (`kill` or Ctrl+C) doesn't always stop the programs it launched. Check and stop leftovers:

```bash
pgrep -af "snakemake|dorado|minimap2|isoquant|run_bambu|longcallR" | cut -c1-120
pkill -f run_bambu     # example
```

Then run with `--unlock` once before starting again.

### Testing on a small subset

To check basecalling and barcode classification only (route B):

```bash
./cdna-pipeline test_sheet.csv -o test_out --targets qc/demux.tsv --set model=hac@v5.2.0
cat test_out/qc/demux.tsv
```

The simulated test data (`tests/simulate.py`, `tests/sim/config.yaml`) exercises the whole pipeline on a tiny reference.

---

## 7. Settings reference

Defaults are in `config/config.yaml`. Override them per analysis with `--config my.yaml` (only the keys you change) or `--set key=value`.

### Paths and tools

| Key | Default | Meaning |
|---|---|---|
| `fasta` | GRCh38 primary assembly (GENCODE) | Genome FASTA, may be gzipped |
| `gtf` | GENCODE v50 | Annotation GTF, may be gzipped |
| `refdir` | `~/references/built` | Where the decompressed genome and minimap2 index are built once and shared |
| `dorado` | `tools/dorado` | dorado binary (v2.2.0 from `setup.sh`) |

### Basecalling

| Key | Default | Meaning |
|---|---|---|
| `kit` | `SQK-PCB114-24` | Barcode kit. dorado extracts UMIs only for PCS114/PCB114 |
| `model` | `hac@v5.2.0` | Model for **all** pod5 input. Keep one per project. `sup` is more accurate but much slower, especially on older GPUs; time a test before choosing it |
| `device` | `cuda:0` | dorado `-x` device |
| `dorado_batchsize` | `0` (auto) | Try 32–96 if basecalling runs out of GPU memory |

### Read filtering, alignment, deduplication

| Key | Default | Meaning |
|---|---|---|
| `min_q` | `10` | Minimum mean read quality |
| `min_len` | `100` | Minimum read length (nt) |
| `index_batch` | `16G` | minimap2 `-I` (whole genome in one index part) |
| `cap_sw_mem` | `100m` | minimap2 default |
| `umi_threshold` | `2` | Maximum UMI edit distance for clustering |
| `missing_umi` | `drop` | `drop` or `keep` reads without a UMI |

### Isoforms, detection, coverage

| Key | Default | Meaning |
|---|---|---|
| `isoform_min_count` | `2` | Molecules for an isoform to count as present in a sample |
| `equal_depth` | `0` | Molecules per sample for equal-depth comparison (0 = smallest sample ≥ `min_library`) |
| `equal_depth_reps` | `10` | Number of random subsamples |
| `genebody_min_count` | `10` | Molecules (summed over samples) for a gene to enter gene body coverage |
| `run_bambu` | `true` | Run bambu |
| `bambu_low_memory` | `false` | `true` only on machines with < 32 GB RAM (much slower) |

### Group comparisons

| Key | Default | Meaning |
|---|---|---|
| `covariates` | `""` | Sample sheet columns added to the DE design, e.g. `"batch,elution"` |
| `min_reps` | `3` | Biological samples needed per condition |
| `min_library` | `10000` | Assigned molecules a sample needs to enter DE (also the floor for equal depth) |
| `alpha` | `0.05` | Significance threshold |
| `de_min_lfc` | `1` | Minimum \|log2FC\| to colour and label a feature in the DE figures |

### Variants and report

| Key | Default | Meaning |
|---|---|---|
| `run_variants` | `true` | Run longcallR and allele-by-isoform |
| `variant_min_read_len` | `200` | Minimum read length for variant calling |
| `variant_min_depth` | `10` | Minimum depth in unique molecules |
| `report_title` | `""` | Title on figures (blank = sample sheet's folder name) |

### Threads per step

`threads:` sets CPU threads for `basecall`, `trim`, `index`, `align`, `dedup`, `isoquant`, `bambu`, `longcallr`. The defaults assume a 20-core workstation (e.g. `align: 12`, `isoquant: 12`); cap them in your settings file when sharing the machine. Snakemake never uses more than `--cores` in total.

---

## 8. Output reference

Everything is under the folder given with `-o`. The folders you'll usually open are **`data_vis/`** (copies of everything worth looking at) and **`tables/`**.

```
OUTDIR/
├── data_vis/            ← start here: report, figures, copies of key tables, README.txt
├── tables/              count tables, isoform presence, equal depth, gene body coverage
├── qc/                  read funnel, per-library orient/dedup stats, demux counts
├── isoquant/            IsoQuant output (cdna/ subfolder)
├── bambu/               bambu output and novel transcripts
├── de_gene/ de_transcript/ dtu/    group comparisons (status.tsv always present)
├── variants/            longcallR VCFs and allele-by-isoform tables
├── genebody/            RSeQC per-sample files and the transcript BED used
├── samples/             deduplicated, pooled molecule BAM per biological sample
├── dedup/               deduplicated BAM per library
├── aligned/             all alignments per library (before deduplication)
├── assigned/            featureCounts per-read gene assignments
├── fastq/               oriented, filtered reads per library
├── trimmed/             trimmed BAM (or link to your BAM) per input
├── basecalled_runs/ demux/ basecalled/    only for pod5 input
├── metadata/            samples.json / samples.tsv from the sample sheet
├── report/              qc_data.json
└── logs/                one log per step and library
```

### `data_vis/`

| File | What it is |
|---|---|
| `figures_all_in_one.html` | Every figure in one self-contained file. Opens offline in any browser, so use this to share or email. Hover for values; the camera icon exports SVG. |
| `figures/index.html` | The same figures; needs the other files in `figures/` (incl. `plotly.min.js`) alongside it. |
| `qc_report.html` | One-page QC summary: read fates, duplication vs depth, molecule length, RNA types, top nuclear genes. |
| `README.txt` | Describes the copied files and the DE/DTU status of this run. |
| `qc/`, `isoquant/`, `tables/`, `bambu/`, `variants/`, `de_gene/`, `de_transcript/`, `dtu/` | Copies of the tables below. |

### Figures

1. **What happened to every read**: share of each library's reads that were low quality, too short, had no primers, didn't align, had no UMI, were PCR duplicates, or were kept as unique molecules (the categories add up to all reads).
2. **Duplication rises with sequencing depth**: duplication rate vs reads kept. A library near saturation (high duplication) won't yield many more molecules from deeper sequencing.
3. **Molecule length**: length distribution of deduplicated molecules per sample, with medians.
3b. **Gene body coverage**: coverage along transcripts, 5′ → 3′.
4. **RNA types**: molecules by GENCODE gene type, with chrM rRNA and chrM mRNA/tRNA shown separately.
5. **Most abundant nuclear genes**: heatmap of each gene's share of a sample's non-chrM molecules (chrM is excluded so it doesn't fill the list).
6. **Genes and transcripts detected**: known features with ≥ 1 molecule.
6b. **Detection at equal depth**: genes, known and novel transcripts after subsampling to the same depth.
7. **Sample similarity**: Spearman correlation of log CPM over genes with ≥ 5 molecules in ≥ 2 samples.
8. **IsoQuant transcript discovery**: known vs novel models and the molecules supporting them; chrM artefacts flagged.
9. **bambu transcripts detected** and 10. **Top 20 novel transcripts (bambu)**.

After these come the differential expression figures, gene level then transcript level (section 5.15). They're also in `data_vis/de_gene/figures/` and `data_vis/de_transcript/figures/` as PNG (300 dpi) and PDF. The heatmap shows features chosen because they differ, so a clean split there is expected; use the PCA to judge whether groups separate.

### `qc/read_funnel.tsv` (one row per library)

| Column | Meaning |
|---|---|
| `input` | Primary reads entering the orient step |
| `low_quality` | Mean Q < `min_q` |
| `too_short` | Length < `min_len` |
| `no_primers_unoriented` | No `TS` tag (no recognisable primers, strand unknown) |
| `kept` | Oriented reads passing the filters |
| `with_umi` | Kept reads carrying a UMI |
| `primary_mapped` | Kept reads with a primary alignment |
| `no_gene` | Mapped reads not assigned to a gene by featureCounts (still deduplicated, by locus) |
| `no_umi` | Mapped reads without a UMI (dropped by default) |
| `unique_molecules` | Molecules after UMI deduplication |
| `duplication_rate` | 1 − unique_molecules ÷ mapped reads with a UMI |

`qc/<library>.orient.json` and `qc/<library>.dedup.json` add the UMI length distribution, forward/reverse counts, unmapped reads and the UMI family-size histogram. `qc/demux.tsv` (pod5 route B only) lists reads per barcode per run, the fraction, and whether the barcode is in the sheet. A high `unclassified` share or reads on unexpected barcodes point to barcode problems.

### `tables/`

| File | Contents |
|---|---|
| `gene_counts.tsv` | Molecules per gene (rows) per sample (columns), from IsoQuant |
| `gene_counts_annotated.tsv` | Same, with `gene_name`, `gene_type`, `chrom`; genes with zero molecules removed |
| `transcript_counts.tsv` | Molecules per transcript, known and novel IsoQuant models |
| `transcript_counts_dtu.tsv` | Same with a `gene_id` column, the DTU input |
| `isoform_presence.tsv` | Per transcript: gene and transcript names, chromosome, `status` (known/novel), `structural_category`, `flag` (chrM artefact), `n_samples_present`, `pattern` (all_samples / recurrent / single_sample / below_min_count), `samples_present`, `total_molecules`, per-sample counts |
| `isoform_presence_equal_depth.tsv` | The same idea at equal depth; per-sample values are the fraction of draws in which the transcript was present. **Use this, not `isoform_presence.tsv`, to compare samples** (e.g. sample-specific isoforms) |
| `equal_depth_summary.tsv` | Per sample: molecules, target, included or not, and genes / known / novel transcripts detected at full depth and at equal depth (mean, min, max) |
| `gene_body_coverage.tsv` | Per sample: summed coverage at each percentile 1–100 (`pct_*`), the same scaled 0–1 (`norm_*`), and the share of coverage in the 5′ and 3′ thirds |

All counts are in **unique molecules**, not reads.

### `isoquant/cdna/`

IsoQuant's own outputs, including `cdna.gene_grouped_counts.tsv` / `_tpm.tsv` (IsoQuant 3.13 names them `cdna.gene_grouped_file_name_counts.tsv`, which the pipeline handles; `data_vis/isoquant/` uses the classic names), transcript counts and TPM, `cdna.transcript_models.gtf` (novel models), `cdna.novel_vs_known.SQANTI-like.tsv`, `cdna.read_assignments.tsv.gz` and `cdna.transcript_model_reads.tsv.gz` (molecule → transcript). TPM values are available here if you need them.

### `bambu/`

`counts_transcript.txt`, `counts_gene.txt`, `CPM_transcript.txt`, `extended_annotations.gtf` (reference + novel), `novel_transcripts.tsv` / `.gtf` (novel only: bambu ID, gene, gene name, locus, per-sample counts, total, number of samples with ≥ 1 read), and `bambu_se.rds` (the R object).

### `de_gene/`, `de_transcript/`, `dtu/`

`status.tsv` is always written and says, for each comparison, `tested`, `skipped` or `condition_excluded`/`sample_excluded`, with the reason. For tested comparisons:

- DE: `<test>_vs_<ref>.tsv` (PyDESeq2 results: baseMean, log2FoldChange, lfcSE, stat, pvalue, padj; **positive log2FC = higher in `<test>`**), the same table with names as `<test>_vs_<ref>.annotated.tsv`, plots in `figures/`, plus `log2_cpm.tsv.gz`.
- DTU: `<test>_vs_<ref>.tsv` with fitted isoform proportions per sample and stageR-adjusted gene and transcript p-values (transcript p-value is NA when the gene isn't significant).

### `variants/`

`<sample>.vcf` (longcallR) and `<sample>.allele_by_isoform.tsv`: for each SNP, the filter, genotype, depth, allele frequency, and per gene/isoform the number of ref, alt and other molecules, with how the isoform was assigned (`unique`, `ambiguous`, `inconsistent`, `unassigned`).

### BAM tags you may meet

| Tag | Set by | Meaning |
|---|---|---|
| `RX` | dorado | UMI as read |
| `TS` | dorado | cDNA strand (`+`/`-`) |
| `pt` | dorado | Estimated poly(A) tail length |
| `BC` | dorado | Barcode classification |
| `BX` | dedup | Consensus UMI of the molecule's cluster |
| `fs` | dedup | Family size: reads collapsed into this molecule |
| `GX` | dedup | Gene ID (featureCounts) |

---

## 9. Reading the results for common study questions

The pipeline doesn't answer these by itself, but this is where each one is best addressed.

| Question | Where to look | How to set it up |
|---|---|---|
| **Reproducibility** (same sample, repeat preps or runs) | Sample similarity figure; `equal_depth_summary.tsv`; `isoform_presence_equal_depth.tsv` | Give each prep/run its own `library` (and `sample`, to keep them separate) and record the patient in `bio_sample` |
| **Batch effects** | Sample similarity; read funnel and duplication per batch; DE with `batch` as condition or covariate | Add a `batch` column; for DE use `condition=batch` or `covariates: "batch"` |
| **PCR cycle number** | Duplication vs depth (more cycles → higher duplication at the same depth); molecule length; equal-depth detection | Add `pcr_cycles`; compare libraries of the same RNA at different cycles |
| **Library prep variables (e.g. elution buffer)** | Read funnel (yield), molecule length, gene body coverage, equal-depth detection; DE with `condition=elution` | Add `elution`; with ≥ 3 samples per level, set it as `condition` for a test |
| **Plasma EV vs tissue** | RNA types, top nuclear genes, gene body coverage, sample similarity; DE/DTU with `condition=plasma/tissue` | `condition` column; ≥ 3 biological samples per group |
| **Novel / sample-specific isoforms** | `isoform_presence_equal_depth.tsv` (pattern, samples_present); `bambu/novel_transcripts.tsv` | Prefer candidates found by both IsoQuant and bambu, present in several samples, and not flagged |

Points to keep in mind when interpreting:

- **Compare detection at equal depth.** A sample with twice the molecules will detect more genes and isoforms for that reason alone.
- **chrM dominates EV libraries.** The top-genes list and gene body coverage exclude chrM on purpose; RNA types show how much of each library is mitochondrial.
- **DE needs real biological replicates.** Libraries of the same patient pooled into one `sample` count as one replicate. With fewer than `min_reps` samples per group the test is skipped, not run with low power.
- **Novel spliced chrM transcripts** are flagged as likely artefacts and should be treated as such.

---

## 10. Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `samplesheet error: line N: barcode 'bp17' not understood` | The column is named `barcode`, which means "basecall from pod5". Rename it: `sed -i '1s/,barcode,/,barcode_primer,/' samples.csv` |
| `samplesheet error: ... path not found` | Typo or a doubled prefix in the path (e.g. `/var/lib/minknow/data//var/lib/minknow/data/...`), or the BAMs aren't finished yet. Check with `cut -d, -f2 samples.csv \| tail -n +2 \| xargs ls -lh` |
| Two libraries' results merged unexpectedly | They share a `library` (merged before dedup) or a `sample` (pooled after). Make names unique, e.g. add `_run1` |
| No DE/DTU results | No `condition` column, fewer than `min_reps` samples per group, or samples below `min_library`. Read `de_gene/status.tsv` |
| `description` is empty in the annotated DE tables | The HGNC download failed (see `logs/de_report_gene.log`). Save the file named there into `refdir`, delete `de_*/figures/.done` and run again |
| Basecalling extremely slow; log says `Unable to parse id '' for GPU device` | dorado can't see the GPU (empty `CUDA_VISIBLE_DEVICES`) and fell back to the CPU. Set `--set device=cuda:0`; check `nvidia-smi` lists a dorado process |
| Basecalling runs out of GPU memory | `--set dorado_batchsize=64` (try 32–96) |
| `No usable reads ... most are no_primers_unoriented` | The BAM was trimmed without writing `TS`/`RX` (e.g. MinKNOW trimming on), or the wrong `kit`. Rebasecall from pod5 with `--kit-name SQK-PCB114-24 --trim all` |
| `no reads for barcodeNN: check the barcode column and the kit` | That barcode isn't in this run, or the wrong kit is set. Check `demux/<run>.counts.tsv` |
| `Directory cannot be locked` | A previous run was interrupted: make sure no Snakemake is running, then add `--unlock` once |
| Everything reruns after `git pull` | Use `--keep-finished` |
| Can't overwrite or delete basecalled BAMs | They're protected on purpose. `chmod u+w` the file first if you really mean to |
| Machine loud/slow after stopping a run | Child processes (bambu, IsoQuant) may still be running: `pgrep -af "isoquant\|run_bambu\|minimap2"` and stop them |
| `Rules with missing metadata: index reference` in a dry run | The shared reference was built by another output folder. Harmless; Snakemake may rebuild the index once |
| IsoQuant errors about arguments or output names | The `cdna-isoquant` environment must be IsoQuant 3.13.x; version 4 isn't supported yet |
| Many short EV reads unmapped | Don't add minimap2 `-s`/`-m` memory options; keep `cap_sw_mem` at the default |
| `permission denied` writing under `/var/lib/minknow/data` | MinKNOW owns that folder. Write outputs under your home folder |

Each step writes a log to `OUTDIR/logs/` (e.g. `logs/align.<library>.log`, `logs/isoquant.log`). When a step fails, the run log names the rule and its log file; read the last lines of that log first.

---

## 11. Methods paragraph

Adapt and fill in the bracketed parts. Record exact versions from your run: `tools/dorado --version`, `conda list -n cdna-core | grep -E "minimap2|samtools|subread|pydeseq2"`, `conda list -n cdna-isoquant | grep isoquant`, `conda list -n cdna-bambu | grep bambu`, `conda list -n cdna-dtu | grep -E "drimseq|stager"`, `conda list -n cdna-rseqc | grep rseqc`, and the `@PG` lines of the BAM headers.

> Libraries were prepared with the cDNA-PCR Barcoding Kit 24 V14 (SQK-PCB114.24, Oxford Nanopore Technologies) and sequenced on [MinION R10.4.1 flow cells]. Raw signal (pod5) was basecalled with Dorado [version] using the [hac/sup] v5.2.0 model with barcode classification and in-line primer trimming (`--kit-name SQK-PCB114-24 --trim all`), which extracts the UMI and cDNA strand of each read. Reads were analysed with a custom Snakemake pipeline (https://github.com/slang314/ont-cdna-pipeline, commit [hash]). Reads with mean quality < 10, length < 100 nt or no identifiable cDNA primers were removed, and the remainder were reoriented to the transcript strand. Reads were aligned to GRCh38 (GENCODE v50 primary assembly) with minimap2 [version] in splice mode (`-ax splice -uf`) guided by annotated junctions, and assigned to genes with featureCounts [version] (stranded, long-read mode). PCR duplicates were removed per library by directional UMI clustering (Smith et al., 2017) using Levenshtein distance ≤ 2 within each gene (or, for unassigned reads, each strand-specific locus), keeping the read with the longest alignment per cluster. Deduplicated libraries from the same biological sample were merged. Transcripts were quantified and novel isoforms identified with IsoQuant 3.13.1 (`--data_type nanopore --stranded forward`), with independent transcript discovery by bambu [version]. All counts are unique molecules. To compare gene and isoform detection between samples, each sample was randomly subsampled to [N] molecules (10 draws). Gene body coverage was computed with RSeQC [version] over the canonical transcript of each expressed nuclear gene. Differential expression was tested with PyDESeq2 [version] and differential transcript usage with DRIMSeq and stageR [versions], requiring at least [3] biological samples per group. RNA variants were called with longcallR [version] on deduplicated molecules.

Key references: IsoQuant (Prjibelski et al., *Nat Biotechnol* 2023); bambu (Chen et al., *Nat Methods* 2023); UMI-tools directional method (Smith et al., *Genome Res* 2017); minimap2 (Li, *Bioinformatics* 2018); featureCounts (Liao et al., *Bioinformatics* 2014); DESeq2 (Love et al., *Genome Biol* 2014) via PyDESeq2 (Muzellec et al., *Bioinformatics* 2023); DRIMSeq (Nowicka & Robinson, *F1000Research* 2016); stageR (Van den Berge et al., *Genome Biol* 2017); RSeQC (Wang et al., *Bioinformatics* 2012).
