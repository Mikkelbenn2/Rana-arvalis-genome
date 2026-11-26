#!/usr/bin/env bash
# Quick checks of the pipeline logic and the dashboard, without the real programs (fake tools, mock results).
#   bash setup/tests/run_tests.sh        (a few seconds; prints PASS/FAIL per check)
set -u
SETUP="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
T=$(mktemp -d); trap 'rm -rf "$T"' EXIT
fails=0
check() { if eval "$2"; then echo "PASS  $1"; else echo "FAIL  $1"; fails=$((fails + 1)); fi; }

# a copy of the repo with one read file, a reference and a fake "rarv_reads" env
cp -R "$SETUP" "$T/"; mkdir -p "$T/1_raw_data/run/fastq_pass" "$T/1_raw_data/run/fastq_fail" "$T/2_reference" "$T/envs/rarv_reads/conda-meta" "$T/envs/rarv_reads/bin"
printf '@r1\nACGT\n+\nIIII\n' | gzip > "$T/1_raw_data/run/fastq_pass/a.fastq.gz"; cp "$T/1_raw_data/run/fastq_pass/a.fastq.gz" "$T/1_raw_data/run/fastq_fail/"
printf '>mt\nACGT\n' > "$T/2_reference/R_temporaria_mitogenome.fasta"
printf '#!/bin/sh\necho "file\tnum_seqs"\n' > "$T/envs/rarv_reads/bin/seqkit"; chmod +x "$T/envs/rarv_reads/bin/seqkit"
run() { RARV_ENV_DIR="$T/envs" bash "$T/setup/rarv_pipeline.sh" "$@" > "$T/out.txt" 2>&1; }

run help;                check "help lists the commands"            "grep -q 'dashboard' $T/out.txt && ! grep -q '^#' $T/out.txt"
run run --dry-run;       check "dry-run skips *_fail/ folders"      "grep -q 'Reads: 1 file' $T/out.txt"
# reads behind a symlinked run folder (like /raw_data on BioCloud): both FASTQ and BAM there -> FASTQ only
mkdir -p "$T/elsewhere/run2/fastq_pass" "$T/elsewhere/run2/bam_pass" "$T/elsewhere/run2/fastq_fail"
cp "$T/1_raw_data/run/fastq_pass/a.fastq.gz" "$T/elsewhere/run2/fastq_pass/b.fastq.gz"; touch "$T/elsewhere/run2/bam_pass/b.bam" "$T/elsewhere/run2/fastq_fail/c.fastq.gz"
ln -s "$T/elsewhere/run2" "$T/1_raw_data/run2"
run run --dry-run;       check "reads behind a symlink are found"    "grep -q 'Reads: 2 file' $T/out.txt && grep -q 'run2/fastq_pass/b.fastq.gz' $T/out.txt"
rm "$T/1_raw_data/run2"
run run --dry-run --force 99_x; check "unknown --force step is refused" "grep -q 'Unknown step' $T/out.txt"
run run;                 check "a failing command mid-step stops it" "! [[ -f $T/3_results/logs/01_read_qc.done ]] && grep -q 'NanoPlot: command not found' $T/3_results/logs/01_read_qc.log"
check "dashboard is built after a failed run" "[[ -s $T/3_results/dashboard.html ]]"
check "settings of the run are saved"        "grep -q '^MIN_LEN' $T/3_results/logs/settings.tsv"

# mito read filter: pieces of one read are summed (circular reference), partial (NUMT-like) reads dropped
ids=$(printf 'r1\t1000\t0\t450\t+\tmt\nr1\t1000\t500\t950\t+\tmt\nr2\t5000\t0\t1500\t+\tmt\nr3\t2000\t100\t1800\t+\tmt\n' \
      | bash -c "MITO_MIN_ALIGNED=0.8; $(sed -n '/^mito_ids() {/,/^}/p' "$SETUP/rarv_pipeline.sh"); mito_ids" | tr '\n' ' ')
check "mito read filter keeps r1 r3, drops r2" "[[ '$ids' == 'r1 r3 ' ]]"

# dashboard on complete, partial and empty mock results
for mode in complete partial; do
  python3 "$SETUP/tests/make_mock_results.py" "$T/mock_$mode" --reads 5000 $([[ $mode == partial ]] && echo --partial) >/dev/null
  python3 "$SETUP/dashboard/build_dashboard.py" "$T/mock_$mode" > /dev/null
  check "dashboard builds from $mode results" "[[ -s $T/mock_$mode/dashboard.html ]] && ! grep -q '__DATA__' $T/mock_$mode/dashboard.html"
done
check "complete mock: 37 genes, step 06 done" "grep -q '\"name\":\"cob\"' $T/mock_complete/dashboard.html && grep -q '\"step\":\"06_summary\",\"status\":\"done\"' $T/mock_complete/dashboard.html"
check "partial mock: step 04 failed"        "grep -q '\"step\":\"04_mito_assembly\",\"status\":\"failed\"' $T/mock_partial/dashboard.html"
mkdir -p "$T/empty"; python3 "$SETUP/dashboard/build_dashboard.py" "$T/empty" > /dev/null
check "dashboard builds with no results"    "[[ -s $T/empty/dashboard.html ]]"

echo; (( fails == 0 )) && echo "All checks passed." || { echo "$fails check(s) failed."; exit 1; }
