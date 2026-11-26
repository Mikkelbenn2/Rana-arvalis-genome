# *Rana arvalis* genome 🐸

**From Oxford Nanopore reads of the moor frog to a polished mitogenome, with a plan for the full nuclear genome.**

`setup/rarv_pipeline.sh` is a single bash script. It takes the ONT reads in `1_raw_data/` and:

1. Checks and filters the reads.
2. Picks out the mitochondrial reads, using the *R. temporaria* mitogenome as a guide.
3. Assembles and polishes the *R. arvalis* mitogenome.
4. Writes one table with the key numbers (read yield, N50, nuclear coverage, mitogenome length, circular or not).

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
  F --> G["06 Summary<br/>mitogenome + key numbers"]
  G --> H["Annotation<br/>MITOS2 (by hand)"]
  H --> I["LAMP primer design"]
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
| 6 | **Summary** | Final mitogenome + `summary.tsv` | One place to look first | `3_results/06_summary/` |
| – | **MITOS2** (Galaxy, by hand) | Finds the 13 protein genes, 2 rRNAs and 22 tRNAs | Confirms the mitogenome is complete and gives gene positions for primer design | – |

---

## Quick start (BioCloud)

```bash
# 1. Get the pipeline (on the login node)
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

You need `conda`, `mamba` or `micromamba` on your PATH (on many servers: `module load miniforge`). Setup creates three conda environments in `setup/envs/` (`reads`, `flye`, `medaka`), so the tools never conflict.

Finished steps are skipped when you run again. To redo a step and everything after it:

```bash
bash setup/rarv_pipeline.sh run --force 04_mito_assembly
```

All settings (threads, filter limits, Slurm memory and time) are at the top of `setup/rarv_pipeline.sh`.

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
│   ├── 06_summary/               R_arvalis_mitogenome.fasta, summary.tsv   ← start here
│   ├── logs/                     one log per step + pipeline.log
│   └── software_versions.txt     exact program versions (for your Methods)
└── setup/
    ├── rarv_pipeline.sh       ← the pipeline
    └── envs/                     conda environments (created by setup)
```

Reads, reference, results and environments are never committed to git (see `.gitignore`).

---

## Reading the results

`3_results/06_summary/summary.tsv`:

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
