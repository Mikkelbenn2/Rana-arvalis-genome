#!/usr/bin/env bash
# =============================================================================
#  rarv_pipeline.sh — Rana arvalis (moor frog): ONT reads -> read QC -> mitogenome
# =============================================================================
#
#  Author        Mikkel Bennetsen (GitHub: @Mikkelbenn2)
#                Aalborg University (AAU), Amphistik project, 2026
#  Version       0.2.1
#  Created       2026-11-26
#  Last updated  2026-11-26
#  License       MIT (see LICENSE)
#
#  AI assistance
#    This pipeline was developed with help from Claude (Anthropic).
#
#  Usage (from the repository folder)
#    bash setup/rarv_pipeline.sh setup            install programs + download the R. temporaria mitogenome (login node, needs internet)
#    bash setup/rarv_pipeline.sh run --dry-run    show the reads found and which steps would run
#    bash setup/rarv_pipeline.sh submit           run everything as one Slurm job (BioCloud)
#    bash setup/rarv_pipeline.sh run              or: run everything here
#    bash setup/rarv_pipeline.sh dashboard        rebuild 3_results/dashboard.html (fast, no Slurm needed)
#    Add --force STEP (e.g. --force 04_mito_assembly) to redo that step and every step after it.
#
#  Steps (one results folder each, in 3_results/)
#    01_read_qc         join reads, read statistics (seqkit) and plots (NanoPlot)
#    02_filtered_reads  remove short and low-quality reads (chopper)
#    03_mito_reads      pick out mitochondrial reads by mapping to R. temporaria (minimap2)
#    04_mito_assembly   assemble the mitogenome (Flye)
#    05_mito_polish     polish it (Medaka)
#    06_summary         final mitogenome, read depth along it, comparison with R. temporaria, key numbers
#    dashboard.html     one interactive page with every result and QC check (built after each run)
#
#  Changelog
#    0.2.1  2026-11-26  Reads behind a symlink in 1_raw_data/ are found (find -L).
#    0.2.0  2026-11-26  Fix: a failing command in the middle of a step now stops the step (set -e was ignored).
#                       Interactive dashboard (3_results/dashboard.html, setup/dashboard/). Conda envs now in
#                       ~/.conda/envs as rarv_reads, rarv_flye, rarv_medaka (BioCloud: visible in ~/envs).
#                       Per-read length/quality tables, depth along the mitogenome, identity to R. temporaria.
#    0.1.0  2026-11-26  Read QC and mitogenome assembly.
# =============================================================================

# ============================== SETTINGS =====================================
THREADS=${SLURM_CPUS_PER_TASK:-8}
MIN_Q=10                      # chopper: minimum mean read quality
MIN_LEN=1000                  # chopper: minimum read length (the DNA is fragmented, so keep >= 1 kb)
MITO_MIN_ALIGNED=0.8          # keep a read as mitochondrial if >= 80 % of it aligns (drops NUMTs)
MITO_MIN_READS=20             # fewer mitochondrial reads than this = stop, too little to assemble
MITO_GENOME_SIZE=17k          # Flye: expected mitogenome size
MITO_ASM_COVERAGE=100         # Flye: use the longest reads up to this coverage
MEDAKA_MODEL=""               # empty = Medaka picks the model from the reads; else e.g. r1041_e82_400bps_sup_v5.0.0
NUCLEAR_GENOME_SIZE=4100000000  # R. temporaria genome size, only used to estimate nuclear coverage

# NCBI search for the reference mitogenome (RefSeq first, any complete one if no RefSeq record)
REF_QUERY='Rana temporaria[Organism] AND mitochondrion[Filter] AND complete genome[Title]'

# Slurm (BioCloud). Leave partition/account empty to use the defaults.
SLURM_PARTITION=""
SLURM_ACCOUNT=""
SLURM_CPUS=16
SLURM_MEM=64G
SLURM_TIME=1-00:00:00

# conda environments: "name:packages" (one env per group, so the tools never conflict).
# Created as rarv_<name> in ENV_DIR. ~/.conda/envs = conda's own folder, so "conda env list" shows them
# (on BioCloud that is ~/envs). Another folder: RARV_ENV_DIR=/path bash setup/rarv_pipeline.sh setup
ENV_DIR=${RARV_ENV_DIR:-$HOME/.conda/envs}
ENVS=(
  "reads:seqkit nanoplot chopper minimap2 samtools entrez-direct"
  "flye:flye"
  "medaka:medaka"
)
# =========================== END OF SETTINGS =================================

set -uo pipefail
# No -e here on purpose: each step runs in its own subshell with -e, so a failure is logged cleanly.

SCRIPT_PATH="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/$(basename "${BASH_SOURCE[0]}")"
SETUP_DIR="$(dirname "$SCRIPT_PATH")"
PROJECT_DIR="$(dirname "$SETUP_DIR")"
RAW_DIR="$PROJECT_DIR/1_raw_data"
REF_DIR="$PROJECT_DIR/2_reference"
RES_DIR="$PROJECT_DIR/3_results"
LOG_DIR="$RES_DIR/logs"
REF_MITO="$REF_DIR/R_temporaria_mitogenome.fasta"
PIPELINE_VERSION="0.2.1"   # keep in sync with the header
MAIN_LOG=/dev/null
DRY_RUN=0
FORCE=""
RERUN=0

log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*" | tee -a "$MAIN_LOG" >&2; }
die() { log "ERROR: $*"; exit 1; }

# use_env NAME: put a conda env's programs first on PATH (called inside a step's subshell)
use_env() {
  [[ -d "$ENV_DIR/rarv_$1/conda-meta" ]] || { echo "conda env 'rarv_$1' missing in $ENV_DIR: run 'bash setup/rarv_pipeline.sh setup'"; exit 1; }
  export PATH="$ENV_DIR/rarv_$1/bin:$PATH"
}

# value TSV COLUMN: one value from a seqkit stats -T table, found by column name (column order differs between versions)
value() { awk -F'\t' -v c="$2" 'NR==1{for(i=1;i<=NF;i++) if($i==c) k=i; next} {print (k ? $k : "NA"); exit}' "$1"; }

# ---------- reads in 1_raw_data/ ----------------------------------------------
# FASTQ (.fastq/.fq, gzipped or not) or unaligned BAM from Dorado, in any subfolders or behind a symlink
# (e.g. ln -s /raw_data/<run folder> 1_raw_data/).
# *_fail/ folders from MinKNOW are skipped. If both FASTQ and BAM are there, only FASTQ is used (same reads twice otherwise).
find_inputs() {
  local f fq=() bam=()
  while IFS= read -r f; do
    case $f in *.bam) bam+=("$f") ;; *) fq+=("$f") ;; esac
  done < <(find -L "$RAW_DIR" -type f -not -path '*_fail/*' \
             \( -name '*.fastq.gz' -o -name '*.fq.gz' -o -name '*.fastq' -o -name '*.fq' -o -name '*.bam' \) | sort)
  if (( ${#fq[@]} )); then
    INPUTS=("${fq[@]}")
    (( ${#bam[@]} )) && log "Found both FASTQ and BAM files: using only the ${#fq[@]} FASTQ files"
  elif (( ${#bam[@]} )); then
    INPUTS=("${bam[@]}")
  else
    die "No reads in $RAW_DIR (.fastq.gz, .fq.gz, .fastq, .fq or unaligned .bam)"
  fi
}

# ---------- the steps (each runs inside its own results folder) ---------------
step_01_read_qc() {
  use_env reads
  local f
  for f in "${INPUTS[@]}"; do          # gzip files can simply be joined
    case $f in
      *.bam) samtools fastq -@ "$THREADS" "$f" | gzip ;;
      *.gz)  cat "$f" ;;
      *)     gzip -c "$f" ;;
    esac
  done > reads.fq.gz
  seqkit stats -a -T -j "$THREADS" reads.fq.gz > read_stats.tsv
  NanoPlot --fastq reads.fq.gz -t "$THREADS" -o nanoplot
  read_table reads.fq.gz > read_length_quality.tsv.gz
}

# read_table FASTQ: length and mean quality of every read (no names, so it stays small) -> dashboard histograms
read_table() { seqkit fx2tab -n -i -l -q -j "$THREADS" "$1" | cut -f2,3 | gzip; }

step_02_filtered_reads() {
  use_env reads
  gunzip -c ../01_read_qc/reads.fq.gz | chopper -q "$MIN_Q" -l "$MIN_LEN" -t "$THREADS" | gzip > filtered.fq.gz
  seqkit stats -a -T -j "$THREADS" filtered.fq.gz > filtered_stats.tsv
  read_table filtered.fq.gz > read_length_quality.tsv.gz
}

step_03_mito_reads() {
  use_env reads
  local n
  minimap2 -x map-ont --secondary=no -t "$THREADS" "$REF_MITO" ../02_filtered_reads/filtered.fq.gz > hits.paf
  # Sum the aligned part per read: reads crossing the start/end of the circular reference align in two pieces
  mito_ids < hits.paf > mito_read_ids.txt
  seqkit grep -f mito_read_ids.txt ../02_filtered_reads/filtered.fq.gz -o mito_reads.fq.gz
  seqkit stats -a -T mito_reads.fq.gz > mito_read_stats.tsv
  n=$(wc -l < mito_read_ids.txt)
  echo "Mitochondrial reads: $n"
  (( n >= MITO_MIN_READS )) || { echo "Too few mitochondrial reads ($n < $MITO_MIN_READS) to assemble"; exit 1; }
}

# mito_ids: PAF on stdin -> IDs of reads where >= MITO_MIN_ALIGNED of the read aligns in total
mito_ids() {
  awk -v f="$MITO_MIN_ALIGNED" '{a[$1] += $4 - $3; len[$1] = $2}
    END {for (r in a) if (a[r] / len[r] >= f) print r}' | sort
}

step_04_mito_assembly() {
  use_env flye
  flye --nano-hq ../03_mito_reads/mito_reads.fq.gz --genome-size "$MITO_GENOME_SIZE" \
    --asm-coverage "$MITO_ASM_COVERAGE" -t "$THREADS" -o .
}

step_05_mito_polish() {
  use_env medaka
  medaka_consensus -i ../03_mito_reads/mito_reads.fq.gz -d ../04_mito_assembly/assembly.fasta \
    -o medaka -t "$THREADS" ${MEDAKA_MODEL:+-m "$MEDAKA_MODEL"}
  cp medaka/consensus.fasta polished.fasta
}

step_06_summary() {
  use_env reads
  local raw=../01_read_qc/read_stats.tsv filt=../02_filtered_reads/filtered_stats.tsv
  local info=../04_mito_assembly/assembly_info.txt best
  cp ../05_mito_polish/polished.fasta R_arvalis_mitogenome.fasta
  seqkit stats -a -T R_arvalis_mitogenome.fasta > mitogenome_stats.tsv
  # read depth along the final mitogenome (dips = weak spots; the ends dip a little because the genome is circular)
  minimap2 -ax map-ont -t "$THREADS" R_arvalis_mitogenome.fasta ../03_mito_reads/mito_reads.fq.gz \
    | samtools sort -@ "$THREADS" -o mito_reads_vs_mitogenome.bam
  samtools index mito_reads_vs_mitogenome.bam
  samtools depth -a mito_reads_vs_mitogenome.bam > mitogenome_depth.tsv
  # compare with R. temporaria (map-ont preset: tolerates the ~10-15 % difference between species)
  minimap2 -c -x map-ont --secondary=no "$REF_MITO" R_arvalis_mitogenome.fasta > vs_R_temporaria.paf
  best=$(grep -v '^#' "$info" | sort -t$'\t' -k2,2nr | head -1)   # longest Flye contig = the mitogenome
  {
    printf 'metric\tvalue\n'
    printf 'raw_reads\t%s\nraw_bases\t%s\nraw_read_N50\t%s\n' "$(value $raw num_seqs)" "$(value $raw sum_len)" "$(value $raw N50)"
    printf 'filtered_reads\t%s\nfiltered_bases\t%s\nfiltered_read_N50\t%s\n' "$(value $filt num_seqs)" "$(value $filt sum_len)" "$(value $filt N50)"
    printf 'nuclear_coverage_x\t%s\n' "$(awk -v b="$(value $filt sum_len)" -v g="$NUCLEAR_GENOME_SIZE" 'BEGIN{printf "%.1f", b/g}')"
    printf 'mito_reads\t%s\n' "$(wc -l < ../03_mito_reads/mito_read_ids.txt | tr -d ' ')"
    printf 'mito_contigs\t%s\n' "$(grep -vc '^#' "$info")"
    printf 'mito_length_bp\t%s\nmito_depth_x\t%s\nmito_circular\t%s\n' \
      "$(cut -f2 <<<"$best")" "$(cut -f3 <<<"$best")" "$(cut -f4 <<<"$best")"
    printf 'identity_to_R_temporaria_pct\t%s\n' "$(awk '{m += $10; b += $11} END {printf "%.2f", b ? 100 * m / b : 0}' vs_R_temporaria.paf)"
  } > summary.tsv
  cat summary.tsv
}

STEPS=(01_read_qc 02_filtered_reads 03_mito_reads 04_mito_assembly 05_mito_polish 06_summary)

# run_step NAME: skip if done earlier (3_results/logs/NAME.done), else run step_NAME in 3_results/NAME/.
# Once a step runs, every later step runs too, so no step works on outdated input.
run_step() {
  local name=$1 out="$RES_DIR/$1" rc t0=$SECONDS
  [[ $name == "$FORCE" ]] && RERUN=1
  if [[ -f "$LOG_DIR/$name.done" && $RERUN -eq 0 ]]; then log "$name: done earlier, skipping"; return 0; fi
  RERUN=1
  if (( DRY_RUN )); then log "$name: would run"; return 0; fi
  log "$name: running (log: 3_results/logs/$name.log)"
  rm -rf "$out" "$LOG_DIR/$name.done"; mkdir -p "$out"
  ( set -e; cd "$out"; "step_$name" ) > "$LOG_DIR/$name.log" 2>&1
  rc=$?
  if (( rc == 0 )); then
    date '+%F %T' > "$LOG_DIR/$name.done"; log "$name: ok ($(( (SECONDS - t0) / 60 )) min)"
  else
    log "$name: FAILED, see 3_results/logs/$name.log"; tail -5 "$LOG_DIR/$name.log" >&2; return 1
  fi
}

do_run() {
  mkdir -p "$LOG_DIR"; MAIN_LOG="$LOG_DIR/pipeline.log"
  [[ -n $FORCE && " ${STEPS[*]} " != *" $FORCE "* ]] && die "Unknown step for --force: $FORCE (steps: ${STEPS[*]})"
  if [[ ! -s $REF_MITO ]]; then
    (( DRY_RUN )) && log "WARNING: reference missing: $REF_MITO (run setup first)" || die "Reference missing: $REF_MITO (run setup first)"
  fi
  find_inputs
  log "Reads: ${#INPUTS[@]} file(s) in 1_raw_data/, threads: $THREADS"
  (( DRY_RUN )) && printf '    %s\n' "${INPUTS[@]#"$RAW_DIR"/}" >&2
  (( DRY_RUN )) || write_settings
  local s rc
  for s in "${STEPS[@]}"; do
    # not "run_step || ...": bash ignores set -e inside anything called left of || or &&,
    # so a failing command in the middle of a step would go unnoticed
    run_step "$s"; rc=$?
    (( rc == 0 )) || { build_dashboard; die "Stopped at $s"; }
  done
  (( DRY_RUN )) && return
  # exact program versions for the Methods section
  ls "$ENV_DIR"/rarv_*/conda-meta/ | grep -E '^(seqkit|nanoplot|chopper|minimap2|samtools|flye|medaka)-[0-9]' \
    | sed 's/\.json$//' > "$RES_DIR/software_versions.txt"
  build_dashboard
  log "All done. Start with 3_results/dashboard.html (open it in a browser)"
}

# settings of this run, shown in the dashboard (and useful for the Methods)
write_settings() {
  local k
  { printf 'setting\tvalue\n'
    for k in PIPELINE_VERSION THREADS MIN_Q MIN_LEN MITO_MIN_ALIGNED MITO_MIN_READS MITO_GENOME_SIZE \
             MITO_ASM_COVERAGE MEDAKA_MODEL NUCLEAR_GENOME_SIZE; do printf '%s\t%s\n' "$k" "${!k}"; done
    printf 'reference\t%s\n' "$(head -1 "$REF_MITO" 2>/dev/null | cut -c2-)"
    printf 'read_files\t%s\n' "${#INPUTS[@]}"
  } > "$LOG_DIR/settings.tsv"
}

# build_dashboard: 3_results/dashboard.html from whatever results exist (python3 standard library only)
build_dashboard() {
  local py=python3
  [[ -x "$ENV_DIR/rarv_reads/bin/python3" ]] && py="$ENV_DIR/rarv_reads/bin/python3"
  "$py" "$SETUP_DIR/dashboard/build_dashboard.py" "$RES_DIR" --steps "$(IFS=,; echo "${STEPS[*]}")" \
    --version "$PIPELINE_VERSION" --env-dir "$ENV_DIR" >&2 \
    || log "WARNING: the dashboard could not be built"
}

do_setup() {
  local conda spec name pkgs fail=0
  for conda in mamba micromamba conda ""; do [[ -n $conda ]] && command -v "$conda" >/dev/null && break; done
  [[ -n $conda ]] || die "conda/mamba not found. Try 'module load miniforge' (or install Miniforge) first."
  # Some of these tools have no Apple Silicon build: use the Intel ones (Rosetta) on a Mac
  [[ "$(uname -sm)" == "Darwin arm64" ]] && export CONDA_SUBDIR=osx-64
  mkdir -p "$ENV_DIR"; MAIN_LOG="$SETUP_DIR/setup.log"
  for spec in "${ENVS[@]}"; do
    name=${spec%%:*}; pkgs=${spec#*:}
    if [[ -d "$ENV_DIR/rarv_$name/conda-meta" ]]; then log "env rarv_$name: already installed"; continue; fi
    log "env rarv_$name: installing $pkgs (into $ENV_DIR)"
    # shellcheck disable=SC2086
    "$conda" create -y -p "$ENV_DIR/rarv_$name" -c conda-forge -c bioconda $pkgs >>"$MAIN_LOG" 2>&1 \
      || { log "env rarv_$name: install FAILED (see setup/setup.log)"; fail=1; }
  done
  if [[ -s $REF_MITO ]]; then
    log "Reference already there: $(head -1 "$REF_MITO")"
  else
    log "Downloading the R. temporaria mitogenome from NCBI"
    ( use_env reads
      for q in "$REF_QUERY AND srcdb_refseq[PROP]" "$REF_QUERY"; do
        esearch -db nuccore -query "$q" | efetch -format fasta | awk '/^>/{n++} n==1' > "$REF_MITO.tmp"
        [[ -s $REF_MITO.tmp ]] && break
      done
      mv "$REF_MITO.tmp" "$REF_MITO" ) || fail=1
    [[ -s $REF_MITO ]] && log "Reference: $(head -1 "$REF_MITO") ($(grep -v '>' "$REF_MITO" | tr -d '\n' | wc -c | tr -d ' ') bp)" \
      || { log "Reference download FAILED: put a R. temporaria mitogenome FASTA at $REF_MITO yourself"; fail=1; }
  fi
  (( fail == 0 )) && log "Setup done. Next: put the reads in 1_raw_data/ and run: bash setup/rarv_pipeline.sh run --dry-run"
  return $fail
}

do_submit() {
  command -v sbatch >/dev/null || die "sbatch not found: run this on the Slurm login node"
  local opts=() jid
  mkdir -p "$LOG_DIR"
  [[ -n $SLURM_PARTITION ]] && opts+=(--partition "$SLURM_PARTITION")
  [[ -n $SLURM_ACCOUNT ]] && opts+=(--account "$SLURM_ACCOUNT")
  jid=$(sbatch --parsable "${opts[@]}" --job-name rarv --cpus-per-task "$SLURM_CPUS" --mem "$SLURM_MEM" \
        --time "$SLURM_TIME" --output "$LOG_DIR/slurm_%j.out" \
        --wrap "bash '$SCRIPT_PATH' run ${FORCE:+--force $FORCE}") || die "sbatch failed"
  echo "Submitted job $jid. Watch with: squeue --me    Progress: 3_results/logs/pipeline.log"
}

usage() { sed -n '/^#  Usage/,/^#$/p' "$SCRIPT_PATH" | sed -e '/^#$/d' -e 's/^#  //'; exit "$1"; }

CMD=${1:-help}; shift || true
while (( $# )); do
  case $1 in
    --dry-run) DRY_RUN=1 ;;
    --force)   FORCE=${2:?--force needs a step name}; shift ;;
    *) echo "Unknown option: $1" >&2; usage 1 ;;
  esac
  shift
done

case $CMD in
  setup)  do_setup ;;
  run)    do_run ;;
  submit) do_submit ;;
  dashboard) [[ -d $RES_DIR ]] || die "No results yet in $RES_DIR"; build_dashboard ;;
  help|-h|--help) usage 0 ;;
  *) echo "Unknown command: $CMD" >&2; usage 1 ;;
esac
