# *Rana arvalis* genome 🐸

**From Oxford Nanopore reads of the moor frog to a polished mitogenome, with a plan for the full nuclear genome.**

`setup/rarv_pipeline.sh` is a single bash script. It takes the ONT reads in `1_raw_data/` and:

1. Checks and filters the reads.
2. Picks out the mitochondrial reads, using the *R. temporaria* mitogenome as a guide.
3. Assembles and polishes the *R. arvalis* mitogenome.
4. Writes one table with the key numbers (read yield, N50, nuclear coverage, mitogenome length, circular or not).
5. Builds an **interactive dashboard** (`3_results/dashboard.html`) with every result and quality check: reads, mitochondrial reads, assembly, mitogenome, annotation, nuclear genome status, logs and program versions.

The mitogenome is the first goal: it is the basis for designing LAMP primers for *R. arvalis*. The nuclear genome needs much more data (see [Nuclear genome: planned](#nuclear-genome-planned)).

Part of the Amphistik project, Aalborg University (AAU), 2026.

---

## Pipeline overview

```mermaid
flowchart TD
  A["1_raw_data/<br/>ONT reads (FASTQ or BAM)"] --> B["01 Read QC<br/>seqkit + NanoPlot"]
  B --> C["02 Filter reads<br/>chopper"]
  C --> D["03 Mitochondrial reads<br/>minimap2"]
  R["2_reference/<br/>R. temporaria mitogenome"] --> D
  D --> E["04 Assembly<br/>Flye"]
  E --> F["05 Polishing<br/>Medaka"]
  F --> G["06 Summary<br/>depth, identity, key numbers"]
  G --> H["07 Annotation<br/>MITOS2 (by hand)"]
  H --> I["LAMP primer design"]
  G --> Q["dashboard.html<br/>all results + QC"]
  H --> Q
  C -. "needs ~30-50x" .-> N["Nuclear genome<br/>(planned)"]
```

---

## What each step does

| # | Program | What it does | Why it matters | Output folder |
|---|---|---|---|---|
| 1 | **seqkit, NanoPlot** | Joins all read files; read count, total bases, read N50, quality, plots | Shows what the sequencing run actually gave before anything else runs | `3_results/01_read_qc/` |
| 2 | **chopper** | Removes reads under 1 kb or below Q10 | Bad reads add noise to the assembly | `3_results/02_filtered_reads/` |
| 3 | **minimap2** | Maps reads to the *R. temporaria* mitogenome and keeps reads where ≥ 80 % of the read aligns | Mitochondrial DNA is a tiny part of the reads. The 80 % rule drops nuclear reads with short copies of mitochondrial DNA (NUMTs) | `3_results/03_mito_reads/` |
| 4 | **Flye** | De novo assembly of the mitochondrial reads | Builds the *R. arvalis* mitogenome from its own reads; the reference is only used to find them | `3_results/04_mito_assembly/` |
| 5 | **Medaka** | Polishing with a Nanopore error model | Fixes small errors. A single indel shifts the reading frame of a gene and can ruin a LAMP primer site | `3_results/05_mito_polish/` |
| 6 | **minimap2, samtools** | Final mitogenome; read depth along it; comparison with *R. temporaria*; `summary.tsv` | Even depth = trustworthy sequence. Identity to *R. temporaria* shows it is a related, but different, frog | `3_results/06_summary/` |
| 7 | **MITOS2** (Galaxy, by hand) | Finds the 13 protein genes, 2 rRNAs and 22 tRNAs | Confirms the mitogenome is complete and gives gene positions for primer design | `3_results/07_mito_annotation/` |
| – | **Dashboard** | One interactive page with every result and QC check | See below | `3_results/dashboard.html` |

---

## Quick start (BioCloud)

```bash
# 1. Get the pipeline into your projects folder (on the login node)
cd ~/projects
git clone https://github.com/Mikkelbenn2/Rana-arvalis-genome.git
cd Rana-arvalis-genome

# 2. Install the programs and download the reference (once; needs internet, so run on the login node)
bash setup/rarv_pipeline.sh setup

# 3. Put the reads in 1_raw_data/ (a MinKNOW folder is fine: *_fail/ folders are skipped)
cp -r /path/to/reads/* 1_raw_data/

# 4. Check that the reads are found, without running anything
bash setup/rarv_pipeline.sh run --dry-run

# 5. Run
bash setup/rarv_pipeline.sh submit      # one Slurm job
bash setup/rarv_pipeline.sh run         # or: run here (use tmux, it takes a while)
```

You need `conda`, `mamba` or `micromamba` on your PATH (on many servers: `module load miniforge`). Setup creates three conda environments, `rarv_reads`, `rarv_flye` and `rarv_medaka`, in conda's own folder `~/.conda/envs`. On BioCloud that is the same as `~/envs`, so they sit next to your other environments and show up in `conda env list`. To put them somewhere else: `RARV_ENV_DIR=/path bash setup/rarv_pipeline.sh setup` (and the same variable for `run`).

Where things go on BioCloud:

```
~/
├── envs/ (= ~/.conda/envs)     rarv_reads/  rarv_flye/  rarv_medaka/   ← created by setup
└── projects/
    └── Rana-arvalis-genome/     ← this repository: reads, reference and results live inside it
```

Finished steps are skipped when you run again. To redo a step and everything after it:

```bash
bash setup/rarv_pipeline.sh run --force 04_mito_assembly
```

All settings (threads, filter limits, Slurm memory and time) are at the top of `setup/rarv_pipeline.sh`.

To check the pipeline logic and the dashboard without real data (a few seconds, no programs needed):

```bash
bash setup/tests/run_tests.sh
```

---

## Folder layout

```
Rana-arvalis-genome/
├── README.md
├── 1_raw_data/                ← your ONT reads (FASTQ, FASTQ.gz or unaligned BAM, in any subfolders)
├── 2_reference/               ← R. temporaria mitogenome (downloaded by setup)
├── 3_results/
│   ├── 01_read_qc/               read_stats.tsv, nanoplot/
│   ├── 02_filtered_reads/        filtered.fq.gz, filtered_stats.tsv
│   ├── 03_mito_reads/            mito_reads.fq.gz, mito_read_stats.tsv
│   ├── 04_mito_assembly/         Flye: assembly.fasta, assembly_info.txt
│   ├── 05_mito_polish/           polished.fasta
│   ├── 06_summary/               R_arvalis_mitogenome.fasta, summary.tsv, depth, comparison with R. temporaria
│   ├── 07_mito_annotation/       your MITOS2 GFF (by hand, see below)
│   ├── logs/                     one log per step + pipeline.log + settings.tsv
│   ├── software_versions.txt     exact program versions (for your Methods)
│   └── dashboard.html            ← start here: every result and QC check in one page
└── setup/
    ├── rarv_pipeline.sh       ← the pipeline
    ├── dashboard/                builds dashboard.html (build_dashboard.py + template)
    └── tests/                    run_tests.sh + mock results for testing
```

Reads, reference and results are never committed to git (see `.gitignore`).

---

## The dashboard

`3_results/dashboard.html` is built after every run, also when a step fails. It is **one file** with all data inside: download it from BioCloud and open it in any browser, or send it to someone. Rebuild it any time (takes seconds, no Slurm job needed):

```bash
bash setup/rarv_pipeline.sh dashboard
```

| Page | What it shows |
|---|---|
| **Overview** | Key numbers, a list of quality checks (green = good, orange = look closer, red = problem, grey = not run yet) and the status of every step |
| **Reads** | Read length and quality before/after filtering, yield by minimum read length (with the 30×/50× needed for the nuclear genome), length × quality heatmap, link to the NanoPlot report |
| **Mito reads** | How much of each read aligns (kept vs NUMT-like), coverage along the *R. temporaria* mitogenome |
| **Mitogenome** | Flye contigs (circular?), read depth along the final mitogenome, GC content, dot plot against *R. temporaria* |
| **Annotation** | Gene map and gene table from MITOS2 (13 protein genes, 22 tRNAs, 2 rRNAs), planned nuclear annotation |
| **Nuclear genome** | Coverage now vs needed, planned assembly steps |
| **Logs & versions** | Settings of the run, program versions and the end of every step's log |

Every table can be searched, sorted and downloaded as CSV. Charts use plotly.js, which is put inside the file from the `rarv_reads` env, so the dashboard also works offline. Pages for steps that have not run yet say so; they fill in when the step runs.

**Annotation (step 7, by hand):** upload `3_results/06_summary/R_arvalis_mitogenome.fasta` to MITOS2 on [usegalaxy.eu](https://usegalaxy.eu) (genetic code 2, vertebrate mitochondrial), put the GFF it gives you in `3_results/07_mito_annotation/`, and run `bash setup/rarv_pipeline.sh dashboard`.

---

## Reading the results

`3_results/06_summary/summary.tsv` (also on the dashboard's Overview):

| Metric | Meaning | What to look for |
|---|---|---|
| `raw_reads`, `raw_bases`, `raw_read_N50` | Reads before filtering | |
| `filtered_reads`, `filtered_bases`, `filtered_read_N50` | Reads after chopper | |
| `nuclear_coverage_x` | Filtered bases ÷ 4.1 Gb (*R. temporaria* genome size) | ≥ 30–50× is needed for a nuclear assembly |
| `mito_reads` | Reads used for the mitogenome | Hundreds or more is plenty |
| `mito_contigs` | Contigs from Flye | Ideally 1 |
| `mito_length_bp` | Length of the longest contig | About 17–22 kb for a frog |
| `mito_depth_x` | Read depth of that contig | |
| `mito_circular` | `Y` if Flye closed the circle | `Y` = complete mitogenome |
| `identity_to_R_temporaria_pct` | % identical bases where the mitogenome aligns to *R. temporaria* | Clearly below 100 %. ≥ 99 % = check the sample is really *R. arvalis* |

If the contig is **not circular**, the most likely cause is a region where *R. arvalis* differs a lot from *R. temporaria* (often the control region), so too few reads there passed the 80 % rule. Try `MITO_MIN_ALIGNED=0.6` in the settings and run with `--force 03_mito_reads`.

---

## Nuclear genome: planned

Not in the script yet. It needs about 30–50× coverage (roughly 120–200 Gb of reads) of long, high-molecular-weight DNA. The tools are chosen; they will be added as numbered steps when the data is there.

| Stage | Tools |
|---|---|
| Assembly | hifiasm (ONT mode), Flye for comparison |
| Polishing | Medaka (if needed) |
| Haplotig removal | purge_dups |
| Contamination | NCBI FCS-GX, BlobToolKit |
| Scaffolding (no Hi-C data) | RagTag against *R. temporaria*, checked with a minimap2 + D-GENIES dot plot |
| Assembly QC | BUSCO / compleasm (tetrapoda), gfastats |
| Repeats | RepeatModeler2 + RepeatMasker |
| Gene prediction (no RNA-seq) | BRAKER (protein mode), Liftoff from *R. temporaria* |
| Annotation QC | BUSCO (protein mode), OMArk, AGAT |
| Function | InterProScan, eggNOG-mapper |
| Non-coding RNA | tRNAscan-SE, Infernal + Rfam |
| Submission | ENA / NCBI |

**Limitations to state in the Methods:** with no Hi-C data, chromosomes are built from the *R. temporaria* order, so rearrangements between the species can't be seen. With no RNA-seq, gene models rest on protein evidence only. With no Illumina data, there is no k-mer quality score (Merqury QV).

---

## Programs used (please cite them)

seqkit · NanoPlot · chopper · minimap2 · samtools · Flye · Medaka · NCBI Entrez Direct · MITOS2

---

## AI assistance

This pipeline was developed with help from Claude (Anthropic).

## License

MIT, see [LICENSE](LICENSE).
