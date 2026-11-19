#!/usr/bin/env python
"""
Does merging help or hurt PAM/TAM detection, and which BBMerge settings are best?

Each strategy turns a read-pair library into PAM/TAM k-mer counts; TAMIPAMI is then run on the control and experimental counts and
scored against the published motif (benchmark/merging/README: the same truth sets as benchmark/downsampling). Strategies:

  R1 raw / R2 raw     the forward (or reverse) read of every pair, no merging, no correction
  BBMerge variants    pairs merged with the settings listed in PARAM_SETS (edit this dictionary to try your own); the merged read is counted
                      and pairs that do not merge are dropped, as in TAMIPAMI
  discard variants    pairs are merged only to find where BBMerge changed a base; reads with a correction in the PAM window (or in the spacer
                      and PAM window, or anywhere) are thrown away and the rest are counted as raw R1, so no base is ever changed
  ecco variants       BBMerge error-corrects the overlap but does not merge, so no pair is dropped; the corrected R1 is counted

Scores per experiment and strategy (at the motif's own k): AUC of the z-scores for motif k-mers against the others (cutoff-free), the
number of BH-significant k-mers and the recall of the motif by them. Strategies keep different numbers of reads, so each is scored
(1) at its own depth, (2) thinned (binomial, as in benchmark/downsampling) to the same number of counted reads per library, the
smallest across strategies, and (3) thinned to a fixed low depth (--low-reads-per-kmer), where differences are largest. Thinned scores
are the mean and standard deviation over --reps replicates.

Choosing settings by these scores on the same libraries is optimistic: pick settings on some enzymes and confirm them on the others.

Usage (bbmerge.sh on PATH):
    python benchmark/merging/run_merge_params.py [--fastq-dir data/fastq] [--jobs 4] [--reps 10]
Counts are cached in results/param_counts.json. Outputs in results/: param_scores.csv, SUMMARY_params.md, merge_params.png
"""
import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_merging_benchmark as rmb  # noqa: E402  (shared helpers: k-mers, truth motifs, PAM extraction, FASTQ reading)

REPO, OUT = rmb.REPO, rmb.OUT


def tamipami_settings():
    from tamipami.config import config
    return list(config["bbmerge"])


def build_strategies():
    base = tamipami_settings()  # e.g. mix=f usejni=t nn=t cutoff=0.901041 pfilter=1

    def without(*keys):
        return [a for a in base if a.split("=")[0] not in keys]

    S = {
        "R1 raw": {"mode": "R1"},
        "R2 raw": {"mode": "R2"},
        "BBMerge TAMIPAMI settings": {"mode": "merge", "args": base},
        "BBMerge defaults": {"mode": "merge", "args": ["usejni=t"]},
        "TAMIPAMI, default pfilter": {"mode": "merge", "args": without("pfilter")},
        "TAMIPAMI, no neural net": {"mode": "merge", "args": without("nn", "cutoff")},
        "TAMIPAMI + strict": {"mode": "merge", "args": base + ["strict=t"]},
        "TAMIPAMI + loose": {"mode": "merge", "args": base + ["loose=t"]},
        "TAMIPAMI + vloose": {"mode": "merge", "args": base + ["vloose=t"]},
        "discard if PAM window corrected": {"mode": "concordant", "args": base, "rule": "pam", "keep_unmerged": False},
        "discard if spacer or PAM corrected": {"mode": "concordant", "args": base, "rule": "spacer_pam", "keep_unmerged": False},
        "discard if corrected anywhere": {"mode": "concordant", "args": base, "rule": "any", "keep_unmerged": False},
        "discard if PAM corrected, keep unmerged R1": {"mode": "concordant", "args": base, "rule": "pam", "keep_unmerged": True},
        "ecco, TAMIPAMI settings": {"mode": "ecco", "args": base},
        "ecco, defaults": {"mode": "ecco", "args": ["usejni=t"]},
    }
    return S


def run_strategy(task):
    """Count PAMs for one library (read-pair files) under one strategy. Returns a JSON-able dict."""
    f1, f2, name, spec, spacer, orientation = task
    pamlen = 5
    t0 = time.time()
    counts = {k: 0 for k in rmb.kmers(pamlen)}
    reads = det = 0

    def tally(seq):
        nonlocal reads, det
        reads += 1
        found, pam = rmb.pam_from_read(seq, spacer, pamlen, orientation)
        det += found
        if pam in counts:
            counts[pam] += 1

    pairs = sum(1 for _ in rmb.read_fastq(f1)) if spec["mode"] in ("merge", "ecco") else 0
    if spec["mode"] == "concordant":
        merged = {}
        from tamipami.fastq import _safe_link
        with tempfile.TemporaryDirectory(prefix="merge_params_") as d, tempfile.TemporaryFile(mode="w+") as err:
            cmd = ["bbmerge.sh", "in1=" + _safe_link(f1, d, "in1"), "in2=" + _safe_link(f2, d, "in2"), "out=stdout.fastq",
                   "interleaved=f"] + spec["args"]
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err, text=True)
            try:
                for i, line in enumerate(proc.stdout):
                    if i % 4 == 0:
                        mid = line[1:].split()[0]
                        mid = mid[:-2] if mid.endswith(("/1", "/2")) else mid
                    elif i % 4 == 1:
                        merged[mid] = line.strip()
            finally:
                proc.stdout.close()
                if proc.wait() != 0:
                    err.seek(0)
                    raise RuntimeError(f"bbmerge failed for {name}: {err.read()[-400:]}")
        for rid, r1 in rmb.read_fastq(f1):
            pairs += 1
            m = merged.get(rid)
            if m is None:
                if spec["keep_unmerged"]:
                    tally(r1)  # no R2 overlap to check it against: kept as is
                continue
            raw, corrected = r1.upper(), m[:len(r1)].upper()
            L = len(corrected)
            diff = [j for j in range(L) if corrected[j] != raw[j]]
            if spec["rule"] == "any":
                keep = not diff
            else:
                searched = corrected.translate(rmb.RC)[::-1]
                start = searched.find(spacer)
                if start == -1:
                    continue  # the spacer is not found in the corrected read, so it gives no PAM either
                end = start + len(spacer)
                changed = {L - 1 - j for j in diff}
                lo, hi = (start - pamlen, start) if orientation == "5prime" else (end, end + pamlen)
                keep = not any(lo <= i < hi for i in changed)
                if spec["rule"] == "spacer_pam":
                    keep = keep and not any(start <= i < end for i in changed)
            if keep:
                tally(raw)  # identical to the corrected read in the checked window
    elif spec["mode"] in ("R1", "R2"):
        for _, seq in rmb.read_fastq(f1 if spec["mode"] == "R1" else f2):
            pairs += 1
            # R1 has the library's forward orientation and is searched reverse-complemented (as count_pam_stream does);
            # R2 is the reverse strand, so its reverse complement is searched through the same function
            tally(seq if spec["mode"] == "R1" else seq.translate(rmb.RC)[::-1])
    else:
        from tamipami.fastq import _safe_link
        with tempfile.TemporaryDirectory(prefix="merge_params_") as d, tempfile.TemporaryFile(mode="w+") as err:
            cmd = ["bbmerge.sh", "in1=" + _safe_link(f1, d, "in1"), "in2=" + _safe_link(f2, d, "in2"), "out=stdout.fastq",
                   "interleaved=f"] + spec["args"] + (["ecco=t", "mix=t"] if spec["mode"] == "ecco" else [])
            proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=err, text=True)
            try:
                for i, line in enumerate(proc.stdout):
                    if i % 4 != 1:
                        continue
                    if spec["mode"] == "ecco" and (i // 4) % 2 == 1:
                        continue  # interleaved output: keep the first read (R1) of each pair
                    tally(line.strip())
                if spec["mode"] == "ecco" and reads != pairs:
                    raise RuntimeError(f"ecco output has {reads} R1 reads for {pairs} pairs ({name}): output is not interleaved as assumed")
            finally:
                proc.stdout.close()
                if proc.wait() != 0:
                    err.seek(0)
                    raise RuntimeError(f"bbmerge failed for {name}: {err.read()[-400:]}")
    return {"key": f"{Path(f1).name}|{name}", "strategy": name, "counts": counts, "reads_counted": reads, "detections": det,
            "pairs": pairs, "counted": sum(counts.values()), "seconds": time.time() - t0}


def score(ctl, exp, orientation, mk, truth):
    """TAMIPAMI on one pair of 5-mer count dicts; returns motif AUC, BH hits and BH recall at k = mk."""
    from tamipami.pam import pamSeqExp
    t = pamSeqExp(ctl=ctl, exp=exp, position=orientation).multikmerdict[mk].set_index("kmers")
    z = t.zscore.to_numpy(float)
    is_t = np.isin(t.index.to_numpy(), list(truth))
    n1, n0 = int(is_t.sum()), int((~is_t).sum())
    auc = (pd.Series(z).rank().to_numpy()[is_t].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    bh = set(t.index[t.is_statistically_cut.astype(bool)])
    return float(auc), len(bh), len(bh & truth) / len(truth)


def thin(counts, target, rng):
    tot = sum(counts.values())
    if target >= tot:
        return dict(counts)
    keys = list(counts)
    return dict(zip(keys, rng.binomial([counts[k] for k in keys], target / tot).tolist()))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", type=Path, default=REPO / "data/fastq")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--reps", type=int, default=10)
    ap.add_argument("--low-reads-per-kmer", type=float, default=100, help="fixed low depth, experimental reads per k-mer of the motif's k")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    from tamipami.config import config
    strategies = build_strategies()
    meta = pd.read_csv(REPO / "data/metadata/experiments.csv", encoding="utf-8-sig")
    meta = meta[~meta.cont1.isin(rmb.EXCLUDED_CONTROLS)]
    cache = OUT / "param_counts.json"
    store = {tuple(d["key"].split("|")): d for d in json.loads(cache.read_text())} if cache.exists() else {}
    tasks, seen = [], set()
    for r in meta.to_dict("records"):
        sp = config["spacer_dict"][r["Control Library"]]
        for f1, f2 in ((r["cont1"], r["cont2"]), (r["exp1"], r["exp2"])):
            for name, spec in strategies.items():
                if (f1, name) not in store and (f1, name) not in seen:
                    seen.add((f1, name))
                    tasks.append((str(args.fastq_dir / f1), str(args.fastq_dir / f2), name, spec, sp["spacer"], sp["orientation"]))
    if tasks:
        print(f"counting {len(tasks)} library/strategy combinations", flush=True)
        with ProcessPoolExecutor(args.jobs) as ex:
            for d in ex.map(run_strategy, tasks):
                store[tuple(d["key"].split("|"))] = d
                print(f"  {d['key']}: {d['reads_counted']:,} reads, {d['detections']:,} detections ({d['seconds']:.0f} s)", flush=True)
                cache.write_text(json.dumps(list(store.values())))

    rng = np.random.default_rng(20261119)
    rows = []
    for r in meta.to_dict("records"):
        sp = config["spacer_dict"][r["Control Library"]]
        enzyme = rmb.DISPLAY_NAMES.get(r["Enzyme"], r["Enzyme"])
        truth = set().union(*(rmb.motif_kmers(m) for m in rmb.TRUTH_MOTIFS.get(r["Enzyme"], [r["PAM_TAM"]])))
        mk = len(r["PAM_TAM"])
        c = {n: store[(r["cont1"], n)] for n in strategies}
        e = {n: store[(r["exp1"], n)] for n in strategies}
        match_c = min(d["counted"] for d in c.values())
        match_e = min(d["counted"] for d in e.values())
        low_e = args.low_reads_per_kmer * 4 ** mk
        low_c = low_e * match_c / match_e  # keep the control-to-experiment depth ratio of the matched setting
        for n in strategies:
            auc, nbh, rec = score(c[n]["counts"], e[n]["counts"], sp["orientation"], mk, truth)
            row = {"experiment": r["Experiment"], "enzyme": enzyme, "k": mk, "strategy": n, "pairs_exp": e[n]["pairs"],
                   "reads_counted_exp": e[n]["reads_counted"], "detections_exp": e[n]["detections"],
                   "detections_per_pair_exp": e[n]["detections"] / e[n]["pairs"], "counted_pams_exp": e[n]["counted"],
                   "auc_native": auc, "bh_hits_native": nbh, "bh_recall_native": rec}
            for tag, te, tc in (("matched", match_e, match_c), ("low", low_e, low_c)):
                if tag == "low" and low_e > min(d["counted"] for d in e.values()):
                    continue
                res = np.array([score(thin(c[n]["counts"], tc, rng), thin(e[n]["counts"], te, rng), sp["orientation"], mk, truth)
                                for _ in range(args.reps)])
                row.update({f"auc_{tag}_mean": res[:, 0].mean(), f"auc_{tag}_sd": res[:, 0].std(ddof=1),
                            f"bh_hits_{tag}_mean": res[:, 1].mean(), f"bh_recall_{tag}_mean": res[:, 2].mean(),
                            f"bh_recall_{tag}_sd": res[:, 2].std(ddof=1), f"depth_{tag}_exp": te})
            rows.append(row)
            print(f"  scored {enzyme} / {n}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "param_scores.csv", index=False)
    write_summary(df)
    try:
        make_plot(df, OUT / "merge_params.png")
    except ImportError:
        pass


def write_summary(df):
    L = ["# Merging strategies and BBMerge settings (generated by run_merge_params.py)\n",
         "Scores at the motif's k. AUC = z-scores of motif k-mers against the others (1 = perfect). Matched = every strategy thinned to the "
         "smallest number of counted reads in the library; low = thinned to a fixed number of experimental reads per k-mer. Mean and SD "
         "over replicate thinnings. Detections per pair = pairs with the spacer found, among all read pairs.\n"]
    for enz, g in df.groupby("enzyme", sort=False):
        L += [f"\n## {enz} (k = {int(g.k.iloc[0])})\n",
              "| Strategy | detections per pair | AUC native | AUC matched | AUC low depth | BH recall native | BH recall matched | BH recall low |",
              "|---|---|---|---|---|---|---|---|"]
        for r in g.itertuples():
            f = lambda m, s: f"{m:.4f} ± {s:.4f}" if pd.notna(m) else ""
            g_ = lambda m, s: f"{m:.2f} ± {s:.2f}" if pd.notna(m) else ""
            L.append(f"| {r.strategy} | {r.detections_per_pair_exp:.3f} | {r.auc_native:.4f} | {f(r.auc_matched_mean, r.auc_matched_sd)} | "
                     f"{f(getattr(r, 'auc_low_mean', np.nan), getattr(r, 'auc_low_sd', np.nan))} | {r.bh_recall_native:.2f} | "
                     f"{g_(r.bh_recall_matched_mean, r.bh_recall_matched_sd)} | "
                     f"{g_(getattr(r, 'bh_recall_low_mean', np.nan), getattr(r, 'bh_recall_low_sd', np.nan))} |")
    (OUT / "SUMMARY_params.md").write_text("\n".join(L) + "\n")


def make_plot(df, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    enz = list(dict.fromkeys(df.enzyme))
    fig, axes = plt.subplots(2, 3, figsize=(16, 8), squeeze=False)
    for a, e in zip(axes.ravel(), enz):
        g = df[df.enzyme == e].reset_index(drop=True)
        y = np.arange(len(g))
        a.errorbar(g.auc_matched_mean, y, xerr=g.auc_matched_sd, fmt="o", color="#444444", label="matched depth", capsize=2)
        if "auc_low_mean" in g and g.auc_low_mean.notna().any():
            a.errorbar(g.auc_low_mean, y + 0.2, xerr=g.auc_low_sd, fmt="s", color="#d95f02", label="low depth", capsize=2)
        a.set_yticks(y, g.strategy, fontsize=7)
        a.invert_yaxis()
        a.set_title(f"{e} (k = {int(g.k.iloc[0])})", fontsize=10)
        a.set_xlabel("motif AUC (mean ± SD of replicates)")
    axes.ravel()[0].legend(fontsize=7)
    for a in axes.ravel()[len(enz):]:
        a.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=300)


if __name__ == "__main__":
    main()
