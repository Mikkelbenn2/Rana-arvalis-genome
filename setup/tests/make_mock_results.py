#!/usr/bin/env python3
"""Writes fake but realistic pipeline results, to test the dashboard without real data.
   python3 setup/tests/make_mock_results.py OUT_DIR [--reads N] [--partial]
   then: python3 setup/dashboard/build_dashboard.py OUT_DIR
--partial stops after step 03 with a failed step 04 (tests the 'not run' / 'failed' views)."""
import argparse, gzip, os, random

ap = argparse.ArgumentParser()
ap.add_argument("out")
ap.add_argument("--reads", type=int, default=200000)
ap.add_argument("--partial", action="store_true")
a = ap.parse_args()
random.seed(1)
R = a.out
STEPS = ["01_read_qc", "02_filtered_reads", "03_mito_reads", "04_mito_assembly", "05_mito_polish", "06_summary"]
for d in STEPS + ["logs", "07_mito_annotation"]:
    os.makedirs(os.path.join(R, d), exist_ok=True)


def w(path, text):
    with open(os.path.join(R, path), "w") as fh:
        fh.write(text)


def stats(name, L):
    L = sorted(L, reverse=True); tot = sum(L); s = 0
    for x in L:
        s += x
        if s >= tot / 2:
            n50 = x; break
    return (f"file\tformat\ttype\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\tN50\tQ20(%)\tAvgQual\n"
            f"{name}\tFASTQ\tDNA\t{len(L)}\t{tot}\t{min(L)}\t{tot / len(L):.1f}\t{max(L)}\t{n50}\t78.2\t15.1\n")


# reads: fragmented DNA, median ~3 kb
reads = [(max(150, int(random.lognormvariate(8.0, 0.8))), round(min(35, max(3, random.gauss(15, 4))), 2)) for _ in range(a.reads)]
filt = [r for r in reads if r[0] >= 1000 and r[1] >= 10]
for step, rs, stat in (("01_read_qc", reads, "read_stats.tsv"), ("02_filtered_reads", filt, "filtered_stats.tsv")):
    with gzip.open(os.path.join(R, step, "read_length_quality.tsv.gz"), "wt") as fh:
        fh.writelines(f"{l}\t{q}\n" for l, q in rs)
    w(f"{step}/{stat}", stats(step, [l for l, _ in rs]))

# mito reads: mostly fully aligned, some partial (NUMTs); low coverage over the control region (start of reference)
REF = 17800
paf, kept = [], []
for i in range(3000):
    L = random.randint(1000, 8000)
    frac = random.choice([1.0] * 8 + [random.uniform(0.05, 0.6)])
    s = random.randint(0, REF - 1)
    if s < 1200 and random.random() < 0.7:
        continue
    al = int(L * frac)
    e = min(REF, s + al)
    paf.append(f"read{i}\t{L}\t0\t{e - s}\t+\tNC_mock_Rtemp_mt\t{REF}\t{s}\t{e}\t{int((e - s) * 0.9)}\t{e - s}\t60\n")
    if (e - s) / L >= 0.8:
        kept.append(L)
w("03_mito_reads/hits.paf", "".join(paf))
w("03_mito_reads/mito_read_ids.txt", "".join(f"r{i}\n" for i in range(len(kept))))
w("03_mito_reads/mito_read_stats.tsv", stats("mito_reads.fq.gz", kept))

done = STEPS[:3] if a.partial else STEPS
log = []
for i, s in enumerate(STEPS):
    if s in done:
        w(f"logs/{s}.done", f"2026-11-26 1{i}:00:00\n")
        w(f"logs/{s}.log", f"### mock log of {s}\nall fine\n")
        log += [f"[2026-11-26 1{i}:00:00] {s}: running (log: 3_results/logs/{s}.log)\n", f"[2026-11-26 1{i}:30:00] {s}: ok ({5 + i} min)\n"]
if a.partial:
    w("logs/04_mito_assembly.log", "[flye] ERROR: No disjointigs were assembled\n")
    log += ["[2026-11-26 14:00:00] 04_mito_assembly: running (log: 3_results/logs/04_mito_assembly.log)\n",
            "[2026-11-26 14:02:00] 04_mito_assembly: FAILED, see 3_results/logs/04_mito_assembly.log\n"]
w("logs/pipeline.log", "".join(log))
w("logs/settings.tsv", "setting\tvalue\nPIPELINE_VERSION\t0.2.0\nTHREADS\t16\nMIN_Q\t10\nMIN_LEN\t1000\nMITO_MIN_ALIGNED\t0.8\n"
  "MITO_MIN_READS\t20\nMITO_GENOME_SIZE\t17k\nMITO_ASM_COVERAGE\t100\nMEDAKA_MODEL\t\nNUCLEAR_GENOME_SIZE\t4100000000\n"
  "reference\tNC_mock Rana temporaria mitochondrion, complete genome\nread_files\t12\n")

if not a.partial:
    L = 17950
    seq = "".join(random.choice("AT" if 300 < i < 1500 else "ACGTT") for i in range(L))   # AT-rich control region
    w("04_mito_assembly/assembly_info.txt", "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n"
      f"contig_1\t{L}\t412\tY\tN\t1\t*\t1\ncontig_2\t2310\t9\tN\tN\t1\t*\t2\n")
    w("05_mito_polish/polished.fasta", f">contig_1\n{seq}\n>contig_2\n{seq[:2300]}\n")
    w("06_summary/R_arvalis_mitogenome.fasta", f">contig_1\n{seq}\n>contig_2\n{seq[:2300]}\n")
    w("06_summary/mitogenome_depth.tsv", "".join(f"contig_1\t{p}\t{max(5, int(400 + random.gauss(0, 25) - (300 if 300 < p < 1500 else 0) - (200 if p < 60 or p > L - 60 else 0)))}\n" for p in range(1, L + 1)))
    w("06_summary/vs_R_temporaria.paf", f"contig_1\t{L}\t1600\t9000\t+\tNC_mock\t{REF}\t1500\t8800\t6600\t7400\t60\n"
      f"contig_1\t{L}\t9100\t17900\t+\tNC_mock\t{REF}\t8900\t17750\t7800\t8800\t60\n")
    w("06_summary/summary.tsv", f"metric\tvalue\nraw_reads\t{len(reads)}\nraw_bases\t{sum(l for l, _ in reads)}\nraw_read_N50\t4100\n"
      f"filtered_reads\t{len(filt)}\nfiltered_bases\t{sum(l for l, _ in filt)}\nfiltered_read_N50\t4600\nnuclear_coverage_x\t{sum(l for l, _ in filt) / 4.1e9:.1f}\n"
      f"mito_reads\t{len(kept)}\nmito_contigs\t2\nmito_length_bp\t{L}\nmito_depth_x\t412\nmito_circular\tY\nidentity_to_R_temporaria_pct\t88.73\n")
    genes = ["trnF", "rrnS", "trnV", "rrnL", "trnL2", "nad1", "trnI", "trnQ", "trnM", "nad2", "trnW", "trnA", "trnN", "trnC", "trnY",
             "cox1", "trnS2", "trnD", "cox2", "trnK", "atp8", "atp6", "cox3", "trnG", "nad3", "trnR", "nad4l", "nad4", "trnH", "trnS1",
             "trnL1", "nad5", "nad6", "trnE", "cob", "trnT", "trnP"]
    pos, gffl = 1600, ["##gff-version 3\n"]
    for g in genes:
        n = 70 if g.startswith("trn") else 950 if g.startswith("rrnS") else 1600 if g.startswith("rrn") else random.randint(160, 1800)
        typ = "tRNA" if g.startswith("trn") else "rRNA" if g.startswith("rrn") else "gene"
        strand = "-" if g in ("trnQ", "trnA", "trnN", "trnC", "trnY", "trnS2", "nad6", "trnE", "trnP") else "+"
        gffl.append(f"contig_1\tmitos\t{typ}\t{pos}\t{pos + n - 1}\t.\t{strand}\t.\tName={g}\n")
        pos += n + 5
    w("07_mito_annotation/mitos.gff", "".join(gffl))
    w("software_versions.txt", "seqkit-2.9.0-h9ee0642_0\nnanoplot-1.44.1-pyhdfd78af_0\nchopper-0.9.0-hdcf5f25_0\nminimap2-2.28-he4a0461_3\n"
      "samtools-1.21-h50ea8bc_0\nflye-2.9.5-py310h275bdba_2\nmedaka-2.0.1-py310h7a5aa4b_0\n")
print(f"Mock results in {R} ({'partial' if a.partial else 'complete'})")
