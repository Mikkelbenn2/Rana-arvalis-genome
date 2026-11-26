#!/usr/bin/env python3
"""Builds 3_results/dashboard.html: ONE html file with every result and QC check of the pipeline inside.
   python3 setup/dashboard/build_dashboard.py [3_results] [--steps a,b,...] [--version X] [--env-dir DIR] [--out FILE]
The pipeline runs this after every run (also a failed one); by hand: bash setup/rarv_pipeline.sh dashboard.
Steps that have not run yet show as "not run". Needs only the python3 standard library.
Per-read data (millions of reads) is turned into histograms here, so the file stays a few MB.
plotly.js (charts) is put inside the file when found in the rarv_reads env (NanoPlot installs it), so the
dashboard works offline; otherwise it is loaded from jsdelivr (needs internet)."""
import argparse, csv, datetime, glob, gzip, json, math, os
from html import escape

here = os.path.dirname(os.path.abspath(__file__))
project = os.path.dirname(os.path.dirname(here))
ap = argparse.ArgumentParser()
ap.add_argument("results", nargs="?", default=os.path.join(project, "3_results"))
ap.add_argument("--out")
ap.add_argument("--steps", default="01_read_qc,02_filtered_reads,03_mito_reads,04_mito_assembly,05_mito_polish,06_summary")
ap.add_argument("--version", default="")
ap.add_argument("--env-dir", default=os.path.expanduser("~/.conda/envs"))
a = ap.parse_args()
R = os.path.abspath(a.results)
out = a.out or os.path.join(R, "dashboard.html")
STEPS = a.steps.split(",")


def P(*x):
    return os.path.join(R, *x)


def rows(path):
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return []
    with open(path, newline="") as fh:
        return [r for r in csv.DictReader(fh, delimiter="\t") if any(r.values())]


def kv(path):   # two-column table (metric/setting, value) -> dict
    return {list(r.values())[0]: list(r.values())[1] for r in rows(path) if len(r) >= 2}


def lines(path):
    if not os.path.isfile(path):
        return []
    with open(path, errors="replace") as fh:
        return fh.read().splitlines()


def fasta(path):
    seqs, name = {}, None
    for ln in lines(path):
        if ln.startswith(">"):
            name = ln[1:].split()[0]; seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


settings = kv(P("logs", "settings.tsv"))
num = lambda k, d: float(settings.get(k) or d)


# ---------- reads: length / quality histograms (01, 02) ----------
LSTEP, QSTEP, QMAX = 0.05, 0.5, 40           # length bins: 10^2 .. 10^6 bp in steps of 0.05 log10
NL = int(4 / LSTEP)
HL, HQ = 40, 30                              # heatmap: 0.1 log10 x 1 Q


def read_hist(path):
    if not os.path.isfile(path):
        return None
    cnt, bases, q = [0] * NL, [0] * NL, [0] * int(QMAX / QSTEP)
    heat = [[0] * HL for _ in range(HQ)]
    n = total = 0; qsum = 0.0
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t")
            try:
                L, Q = int(f[0]), float(f[1])
            except (ValueError, IndexError):
                continue
            lg = math.log10(L) if L > 0 else 0
            li = min(max(int((lg - 2) / LSTEP), 0), NL - 1)
            cnt[li] += 1; bases[li] += L
            q[min(max(int(Q / QSTEP), 0), len(q) - 1)] += 1
            heat[min(int(Q), HQ - 1)][min(max(int((lg - 2) / 0.1), 0), HL - 1)] += 1
            n += 1; total += L; qsum += Q
    at_least, s = [0] * NL, 0                # bases in reads >= each bin's lower edge
    for i in range(NL - 1, -1, -1):
        s += bases[i]; at_least[i] = s
    return {"n": n, "bases": total, "meanQ": round(qsum / n, 2) if n else None,
            "len_edges": [round(10 ** (2 + i * LSTEP)) for i in range(NL)], "len_count": cnt,
            "bases_at_least": at_least, "q_edges": [i * QSTEP for i in range(len(q))], "q_count": q,
            "heat": heat, "heat_x": [round(10 ** (2 + (i + 0.5) * 0.1)) for i in range(HL)], "heat_y": list(range(HQ))}


def seqkit_row(path):
    r = rows(path)
    return r[0] if r else {}


# ---------- mitochondrial reads (03): aligned fraction per read, coverage along R. temporaria ----------
def mito_hits(path, thr):
    if not os.path.isfile(path):
        return None
    aligned, qlen, ivs, tlen, tname = {}, {}, [], 0, ""
    for ln in lines(path):
        f = ln.split("\t")
        if len(f) < 9:
            continue
        aligned[f[0]] = aligned.get(f[0], 0) + int(f[3]) - int(f[2]); qlen[f[0]] = int(f[1])
        tname, tlen = f[5], int(f[6]); ivs.append((f[0], int(f[7]), int(f[8])))
    frac = {k: min(1.0, aligned[k] / qlen[k]) for k in aligned}
    hist = [0] * 50
    for v in frac.values():
        hist[min(int(v * 50), 49)] += 1
    keep = {k for k, v in frac.items() if v >= thr}
    diff = [0] * (tlen + 1)
    for qn, s, e in ivs:
        if qn in keep:
            diff[s] += 1; diff[e] -= 1
    cov, d, B = [], 0, 50
    for i in range(tlen):
        d += diff[i]
        if i % B == 0:
            cov.append(0)
        cov[-1] += d
    cov = [round(c / B, 1) for c in cov]
    return {"reads_hit": len(frac), "reads_kept": len(keep), "threshold": thr, "frac_hist": hist,
            "ref": tname, "ref_len": tlen, "cov_x": [i * B for i in range(len(cov))], "cov": cov}


# ---------- final mitogenome (06): depth, GC, comparison with R. temporaria ----------
def depth(path, B=50):
    per = {}
    for ln in lines(path):
        f = ln.split("\t")
        if len(f) == 3:
            per.setdefault(f[0], []).append(int(f[2]))
    res = {}
    for c, d in per.items():
        res[c] = {"x": list(range(0, len(d), B)), "y": [round(sum(d[i:i + B]) / len(d[i:i + B]), 1) for i in range(0, len(d), B)],
                  "mean": round(sum(d) / len(d), 1), "min": min(d), "zero_bp": sum(1 for v in d if v == 0)}
    return res


def gc(seqs, W=100):
    return {c: {"x": list(range(0, len(s), W)),
                "y": [round(100 * sum(b in "GCgc" for b in s[i:i + W]) / max(1, len(s[i:i + W])), 1) for i in range(0, len(s), W)],
                "gc": round(100 * sum(b in "GCgc" for b in s) / max(1, len(s)), 2)} for c, s in seqs.items()}


def paf_blocks(path):
    out = []
    for ln in lines(path):
        f = ln.split("\t")
        if len(f) >= 12:
            out.append({"q": f[0], "qlen": int(f[1]), "qs": int(f[2]), "qe": int(f[3]), "strand": f[4], "t": f[5],
                        "tlen": int(f[6]), "ts": int(f[7]), "te": int(f[8]), "match": int(f[9]), "block": int(f[10])})
    return out


def gff(paths):
    """MITOS2 (or any GFF3) features -> [type, start, end, strand, name, class]; duplicates (gene + CDS) once"""
    feats, seen = [], set()
    for p in paths:
        for ln in lines(p):
            f = ln.split("\t")
            if ln.startswith("#") or len(f) < 9:
                continue
            attr = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            name = attr.get("Name") or attr.get("gene") or attr.get("ID") or f[2]
            low, typ = name.lower(), f[2]
            cls = ("tRNA" if typ == "tRNA" or low.startswith("trn") else
                   "rRNA" if typ == "rRNA" or low.startswith("rrn") else
                   "protein" if typ in ("gene", "CDS") else "other")
            key = (name.split("_")[0], f[3], f[4])
            if typ in ("exon", "mRNA", "region", "source") or key in seen:
                continue
            seen.add(key)
            feats.append({"type": typ, "start": int(f[3]), "end": int(f[4]), "strand": f[6], "name": name, "class": cls})
    return sorted(feats, key=lambda x: x["start"])


# ---------- step status from the logs ----------
def status():
    last = {}
    for ln in lines(P("logs", "pipeline.log")):
        for s in STEPS:
            tag = f"] {s}: "
            if tag in ln:
                msg = ln.split(tag, 1)[1]
                last[s] = {"time": ln[1:20], "msg": msg}
    res = []
    for s in STEPS:
        done = lines(P("logs", s + ".done"))
        msg = last.get(s, {}).get("msg", "")
        st = ("done" if done else "failed" if msg.startswith("FAILED") else
              "running or stopped" if msg.startswith("running") else "not run")
        mins = msg[msg.find("(") + 1:msg.find(" min)")] if msg.startswith("ok (") else ""
        res.append({"step": s, "status": st, "finished": done[0] if done else "", "minutes": mins,
                    "log": lines(P("logs", s + ".log"))[-60:]})
    return res


thr = num("MITO_MIN_ALIGNED", 0.8)
final = fasta(P("06_summary", "R_arvalis_mitogenome.fasta"))
data = {
    "version": a.version, "built": datetime.datetime.now().strftime("%Y-%m-%d %H:%M"), "source": R,
    "steps": status(), "settings": settings, "summary": kv(P("06_summary", "summary.tsv")),
    "versions": [x for x in lines(P("software_versions.txt")) if x.strip()],
    "reads": {"raw": read_hist(P("01_read_qc", "read_length_quality.tsv.gz")),
              "filtered": read_hist(P("02_filtered_reads", "read_length_quality.tsv.gz")),
              "raw_stats": seqkit_row(P("01_read_qc", "read_stats.tsv")),
              "filtered_stats": seqkit_row(P("02_filtered_reads", "filtered_stats.tsv")),
              "nanoplot": os.path.isfile(P("01_read_qc", "nanoplot", "NanoPlot-report.html"))},
    "mito_reads": mito_hits(P("03_mito_reads", "hits.paf"), thr),
    "mito_read_stats": seqkit_row(P("03_mito_reads", "mito_read_stats.tsv")),
    "flye": rows(P("04_mito_assembly", "assembly_info.txt")),
    "polished": {k: len(v) for k, v in fasta(P("05_mito_polish", "polished.fasta")).items()},
    "mitogenome": {k: len(v) for k, v in final.items()},
    "depth": depth(P("06_summary", "mitogenome_depth.tsv")), "gc": gc(final),
    "vs_ref": paf_blocks(P("06_summary", "vs_R_temporaria.paf")),
    "annotation": gff(sorted(glob.glob(P("07_mito_annotation", "*.gff*")))),
}


def plotly_js():
    for p in glob.glob(os.path.join(a.env_dir, "rarv_reads", "lib", "python3*", "site-packages", "plotly", "package_data", "plotly.min.js")):
        return "<script>" + open(p).read().replace("</script", "<\\/script") + "</script>", p
    return '<script src="https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"></script>', "jsdelivr (online)"


js, js_from = plotly_js()
html = open(os.path.join(here, "dashboard_template.html")).read()
blob = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")   # safe inside <script>
html = html.replace("__DATA__", blob).replace("__PLOTLY__", js)       # plotly last: never searched for tokens
with open(out, "w") as fh:
    fh.write(html)
print(f"Dashboard: {out} ({os.path.getsize(out) / 1e6:.1f} MB; plotly.js from {js_from})")
