#!/usr/bin/env python
"""
Read-depth downsampling: how few reads does TAMIPAMI need to recover a known PAM/TAM?

Responds to Reviewer 1, comment 6 (detection limit / power). Uses only the lab's own experiments in data/fastq
(data/metadata/experiments.csv); no HT-PAMDA data.

For each experiment the full-depth control and experimental 5-mer counts are made once (paired reads merged with bbmerge,
as in the TAMIPAMI workflow) and cached. Each depth fraction f then thins BOTH libraries by independent binomial draws
(equivalent to keeping each read with probability f), reruns TAMIPAMI exactly as the CLI does, and takes the k-mers
selected by the automatic cutoff (limit_cutoff with MAX_SELECTED_FRACTION) at k = the length of the published motif.

Truth is the set of k-mers matching the published motif in experiments.csv (e.g. NGG, TTTV, TTCAC). Metrics per run:
  auc          threshold-free: probability that a motif k-mer has a higher z-score than a non-motif k-mer (1.0 = all motif
               k-mers rank above all others, 0.5 = chance). Does not depend on any cutoff.
  top_n_recall share of the motif's k-mers among the n highest z-scores, n = number of motif k-mers (also cutoff-free)
  recall_bh / precision_bh   the same, for the k-mers with Benjamini-Hochberg q <= 0.05 and z > 0
  recall_auto / precision_auto / jaccard_vs_full   the k-mers chosen by the automatic cutoff, and their overlap with the
               automatic selection at full depth. The automatic cutoff is a two-group split of the z-scores, not a significance
               test, so these are noisy and are reported for completeness (see README).
Depths are set as target experimental reads per k-mer (reads / 4^k, k = motif length), the same list for every enzyme; targets above
an experiment's own full depth are skipped, and the unthinned run is always kept as the reference.

Usage (bbmerge.sh on PATH, e.g. the conda environment from conda-requirements.txt):
    python benchmark/downsampling/run_downsampling.py [--fastq-dir data/fastq] [--reps 50] [--jobs 4]
Outputs in benchmark/downsampling/results/: counts_5mer.json (cache), downsampling_runs.csv, downsampling_summary.csv,
downsampling.png (if matplotlib is present), SUMMARY.md. Seeds are fixed, so reruns are identical.
"""
import argparse
import itertools
import json
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

OUT = Path(__file__).resolve().parent / "results"
SEED = 20260119
# RTW554 control 2 (LibraryRTW554_*_002) is not used: it is partly digested (see benchmark/null_control/README.md), so the SpCas9
# experiment paired with it (experiment 2) is left out.
# Truth sets that extend the published motif. AsCas12a also cleaves GTTV and, less well, GCTV (Acidaminococcus sp. Cas12a
# non-canonical PAMs, FEMS Microbiol Lett 2019;366(8):fnz085, doi 10.1093/femsle/fnz085). This source was found after the first
# results, so the published TTTV label is still scored (the *_canon columns) as the primary, pre-specified truth.
TRUTH_MOTIFS = {"AsCas12a": ["TTTV", "GTTV", "GCTV"]}
DISPLAY_NAMES = {"SpyCas9": "SpCas9"}  # experiments.csv says SpyCas9; the paper's name is SpCas9
EXCLUDED_CONTROLS = {"LibraryRTW554_R1_002.fastq.gz"}
FPR_GRID = np.linspace(0, 1, 101)
RECALL_GRID = np.linspace(0, 1, 21)
# Depths are set as a TARGET number of experimental reads per k-mer, the same for every enzyme (reads / 4^k, with k the motif
# length), so enzymes with different k are compared at equal counts per k-mer. Each target becomes a thinning fraction for each
# experiment, fraction = target / the experiment's full-depth reads per k-mer. Targets above an experiment's full depth are skipped,
# so deeper targets exist only for the deeper experiments. The unthinned full-depth run is always included as the reference.
# 200, 150, 75 and 35 are denser steps where recall changed most in the first run.
TARGET_READS_PER_KMER = [20000, 10000, 5000, 1000, 800, 500, 300, 200, 150, 100, 75, 50, 35, 20]
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "N": "[ACGT]", "V": "[ACG]", "R": "[AG]", "Y": "[CT]",
         "W": "[AT]", "S": "[CG]", "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]"}


def kmers(k):
    return ["".join(p) for p in itertools.product("ACGT", repeat=k)]


def motif_kmers(motif):
    rx = re.compile("".join(IUPAC[c] for c in motif) + "$")
    return {m for m in kmers(len(motif)) if rx.match(m)}


def full_counts(fastq_dir, cache):
    """Full-depth 5-mer counts for each experiment's control and experimental library (cached)."""
    if cache.exists():
        return json.loads(cache.read_text())
    from tamipami.config import config
    from tamipami.fastq import process
    meta = pd.read_csv(REPO / "data/metadata/experiments.csv", encoding="utf-8-sig")
    res, memo = {}, {}  # memo: several experiments share a control, so merge and count each FASTQ pair once
    for r in meta.itertuples(index=False):
        if r.cont1 in EXCLUDED_CONTROLS:
            print(f"skipping experiment {r.Experiment} ({r.Enzyme}): control {r.cont1} is excluded", flush=True)
            continue
        lib = r[3]  # "Control Library"
        sp = config["spacer_dict"][lib]
        entry = {"enzyme": r.Enzyme, "motif": r.PAM_TAM, "orientation": sp["orientation"], "library": lib}
        for role, f1, f2 in (("control", r.cont1, r.cont2), ("experiment", r.exp1, r.exp2)):
            if (f1, f2) not in memo:
                memo[(f1, f2)] = process(str(fastq_dir / f1), str(fastq_dir / f2), 5, sp["spacer"], sp["orientation"])
            counts, reads, _ = memo[(f1, f2)]
            entry[role] = counts
            entry[role + "_merged_reads"] = reads
            print(f"experiment {r.Experiment} {r.Enzyme} {role}: {reads:,} merged reads", flush=True)
        res[str(r.Experiment)] = entry
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(res))
    return res


def set_metrics(names, z, bh, truth):
    """Cutoff-free and BH metrics of one ranked k-mer table against a truth set."""
    is_truth = np.isin(names, list(truth))
    n1, n0 = int(is_truth.sum()), int((~is_truth).sum())
    ranks = pd.Series(z).rank().to_numpy()
    auc = (ranks[is_truth].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    top = set(names[np.argsort(-z, kind="stable")[:n1]])
    return dict(auc=auc, top_n_recall=len(top & truth) / len(truth), recall_bh=len(bh & truth) / len(truth),
                precision_bh=len(bh & truth) / len(bh) if bh else np.nan)


def score(table, orientation_unused, truth, cutoff, canon=None):
    """Metrics for one TAMIPAMI table (columns kmers, zscore, is_statistically_cut) against the motif k-mers."""
    z = table["zscore"].to_numpy(float)
    names = table["kmers"].to_numpy()
    is_truth = np.isin(names, list(truth))
    n1, n0 = int(is_truth.sum()), int((~is_truth).sum())
    ranks = pd.Series(z).rank().to_numpy()  # average ranks for ties
    auc = (ranks[is_truth].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    top = set(names[np.argsort(-z, kind="stable")[:n1]])
    bh = set(names[table["is_statistically_cut"].to_numpy().astype(bool)])
    sel = set(names[z >= cutoff])
    order = np.argsort(-z, kind="stable")
    hit = is_truth[order]
    tpr_c, fpr_c = np.cumsum(hit) / n1, np.cumsum(~hit) / n0
    roc = np.interp(FPR_GRID, np.r_[0, fpr_c], np.r_[0, tpr_c])
    prec_c = np.cumsum(hit) / np.arange(1, len(hit) + 1)
    pr_curve = [float(prec_c[tpr_c >= r - 1e-9].max()) if r > 0 else float(prec_c[hit].max()) for r in RECALL_GRID]  # interpolated precision
    pr = lambda sset: (len(sset & truth) / len(truth), len(sset & truth) / len(sset) if sset else np.nan)
    rec_a, prec_a = pr(sel)
    rec_b, prec_b = pr(bh)
    extra = {}
    if canon is not None and canon != truth:  # also score the published motif alone
        extra = {k + "_canon": v for k, v in set_metrics(names, z, bh, canon).items()}
    return dict(auc=auc, top_n_recall=len(top & truth) / len(truth), n_bh=len(bh), recall_bh=rec_b, precision_bh=prec_b, **extra,
                n_selected=len(sel), recall_auto=rec_a, precision_auto=prec_a, auto_cutoff=float(cutoff),
                roc_tpr=json.dumps(np.round(roc, 4).tolist()), pr_precision=json.dumps(np.round(pr_curve, 4).tolist()),
                selected="|".join(sorted(sel)))


def analyze(ctl, exp, orientation, k, truth, canon=None):
    from tamipami.pam import MAX_SELECTED_FRACTION, pamSeqExp
    obj = pamSeqExp(ctl=ctl, exp=exp, position=orientation)
    cut = obj.limit_cutoff(k, obj.find_breakpoint(k), MAX_SELECTED_FRACTION)
    return score(obj.multikmerdict[k], orientation, truth, cut, canon)


def one_run(args):
    key, entry, frac, target, rep, seed = args
    names = kmers(5)
    rng = np.random.default_rng(seed)
    ctl_full = np.array([entry["control"].get(m, 0) for m in names])
    exp_full = np.array([entry["experiment"].get(m, 0) for m in names])
    if frac < 1.0:
        ctl, exp = rng.binomial(ctl_full, frac), rng.binomial(exp_full, frac)
    else:
        ctl, exp = ctl_full, exp_full
    ctl_d, exp_d = dict(zip(names, ctl.tolist())), dict(zip(names, exp.tolist()))
    k = len(entry["motif"])
    motifs = TRUTH_MOTIFS.get(entry["enzyme"], [entry["motif"]])
    truth = set().union(*(motif_kmers(m) for m in motifs))
    row = {"experiment": key, "enzyme": DISPLAY_NAMES.get(entry["enzyme"], entry["enzyme"]), "motif": "+".join(motifs), "published_motif": entry["motif"], "k": k, "fraction": frac, "target_reads_per_kmer": target, "rep": rep,
           "control_reads": int(ctl.sum()), "experiment_reads": int(exp.sum()),
           "reads_per_kmer": float(exp.sum()) / 4 ** k, "error": ""}
    try:
        row.update(analyze(ctl_d, exp_d, entry["orientation"], k, truth, motif_kmers(entry["motif"])))
    except Exception as e:  # keep going; recorded in the output
        row["error"] = f"{type(e).__name__}: {e}"
    return row


METRICS = ["auc", "top_n_recall", "recall_bh", "precision_bh", "recall_auto", "precision_auto", "jaccard_vs_full"]


def summarize(runs):
    full = runs[runs.fraction == 1.0].set_index("experiment")["selected"].to_dict()
    jac = []
    for r in runs.itertuples():
        a = set(str(r.selected).split("|")) - {"", "nan"}
        b = set(str(full.get(r.experiment, "")).split("|")) - {"", "nan"}
        jac.append(len(a & b) / len(a | b) if (a | b) else np.nan)
    runs["jaccard_vs_full"] = jac
    g = runs[runs.error.fillna("") == ""].groupby(["experiment", "enzyme", "motif", "k", "fraction"], sort=False)
    parts = [g.agg(target_reads_per_kmer=("target_reads_per_kmer", "first"), reps=("rep", "count"), experiment_reads=("experiment_reads", "mean"), reads_per_kmer=("reads_per_kmer", "mean"),
                   n_bh_mean=("n_bh", "mean"), n_selected_mean=("n_selected", "mean"))]
    for m in METRICS + [c for c in runs.columns if c.endswith("_canon")]:
        parts.append(g[m].agg(**{m + "_mean": "mean", m + "_lo": lambda x: np.nanpercentile(x, 2.5),
                                 m + "_hi": lambda x: np.nanpercentile(x, 97.5)}))
    out = pd.concat(parts, axis=1).reset_index()
    order = {e: i for i, e in enumerate(runs.experiment.unique())}
    out = out.sort_values(["experiment", "fraction"], key=lambda c: c.map(order) if c.name == "experiment" else -c).reset_index(drop=True)
    return runs, out


def make_plot(s, path):
    """Main figure: one small panel per enzyme with AUC and BH recall against depth (mean, 2.5-97.5% band)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    groups = list(s.groupby(["enzyme", "motif"], sort=False))
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.5), sharey=True)
    for ax, ((e, m), g) in zip(axes.ravel(), groups):
        x = g.reads_per_kmer.to_numpy(float)
        for c, lab, col in (("auc", "AUC (z-score ranking)", "#1b6ca8"), ("recall_bh", "Recall, BH-significant", "#d95f02")):
            ax.plot(x, g[c + "_mean"], marker="o", ms=3, lw=1.3, color=col, label=lab)
            ax.fill_between(x, g[c + "_lo"], g[c + "_hi"], color=col, alpha=0.2, lw=0)
        for c, col in (("auc_canon", "#1b6ca8"), ("recall_bh_canon", "#d95f02")):  # published motif alone, where it differs
            if c + "_mean" in g and g[c + "_mean"].notna().any():
                ax.plot(x, g[c + "_mean"], lw=1, ls="--", color=col, label="published motif only: " + c.replace("_canon", "").replace("_", " "))
        ax.set_xscale("log")
        ax.set_ylim(-0.02, 1.05)
        ax.axhline(0.5, color="grey", lw=0.5, ls=":")
        k = int(g.k.iloc[0])
        ax.set_title(f"{e} ({m}, k={k})", fontsize=10)
        top = ax.secondary_xaxis("top", functions=(lambda v, k=k: v * 4 ** k, lambda v, k=k: v / 4 ** k))
        top.set_xlabel("experimental reads (total)", fontsize=8)
        top.tick_params(labelsize=7)
        ax.set_xlabel("experimental reads per k-mer", fontsize=8)
    for ax in axes[:, 0]:
        ax.set_ylabel("score")
    axes[0, 0].legend(fontsize=7, loc="lower right")
    fig.suptitle("Recovery of the published PAM/TAM as reads are thinned (mean and 2.5-97.5% range)", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def make_curve_plot(runs, path):
    """Supplement: ROC (top) and precision-recall (bottom) curves per enzyme, one line per depth (mean over replicates)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ok = runs[runs.error.fillna("") == ""]
    shown = [None, 1000, 300, 100, 50, 20]  # None = the unthinned full-depth run; others are target reads per k-mer
    groups = list(ok.groupby(["enzyme", "motif"], sort=False))
    fig, axes = plt.subplots(2, len(groups), figsize=(3.1 * len(groups), 6), sharex="row", sharey="row", squeeze=False)
    cmap = plt.get_cmap("viridis_r")
    for j, ((e, m), g) in enumerate(groups):
        k = int(g.k.iloc[0])
        curves = []
        for i, t in enumerate(shown):
            h = g[g.fraction == 1.0] if t is None else g[g.target_reads_per_kmer == t]
            if h.empty:
                continue
            roc = np.mean([json.loads(v) for v in h.roc_tpr], axis=0)
            prc = np.mean([json.loads(v) for v in h.pr_precision], axis=0)
            curves.append((roc, prc))
            col = cmap(i / (len(shown) - 1))
            # deepest first and thickest, so curves that coincide stay visible underneath the thinner, dashed shallower ones
            lw, ls = 3.4 - 0.5 * i, ["-", "--", "-.", ":", "--", ":"][i % 6]
            lab = f"{h.reads_per_kmer.mean():,.0f} reads/k-mer"
            axes[0, j].plot(FPR_GRID, roc, color=col, lw=lw, ls=ls, label=lab)
            axes[1, j].plot(RECALL_GRID, prc, color=col, lw=lw, ls=ls)
        if len(curves) > 1 and max(np.abs(c[0] - curves[0][0]).max() for c in curves) < 0.02:
            axes[0, j].text(0.5, 0.35, "all depths overlap", ha="center", fontsize=7, style="italic")
        axes[0, j].plot([0, 1], [0, 1], color="grey", lw=0.5, ls=":")
        axes[0, j].set_title(f"{e} ({m}, k={k})", fontsize=9)
        axes[0, j].legend(fontsize=6, loc="lower right")
        axes[1, j].set_xlabel("recall", fontsize=8)
        axes[0, j].set_xlabel("false-positive rate", fontsize=8)
    axes[0, 0].set_ylabel("true-positive rate (ROC)")
    axes[1, 0].set_ylabel("interpolated precision")
    fig.tight_layout()
    fig.savefig(path, dpi=300)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", type=Path, default=REPO / "data/fastq")
    ap.add_argument("--reps", type=int, default=20, help="thinning replicates per experiment and depth (fraction 1.0 runs once)")
    ap.add_argument("--min-reads-per-kmer", type=float, default=10,
                    help="skip depths below this many experimental reads per k-mer (default 10; the earlier run showed the "
                         "BH null estimate fails below about 6)")
    ap.add_argument("--jobs", type=int, default=1)
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    counts = full_counts(args.fastq_dir, OUT / "counts_5mer.json")
    ss = np.random.SeedSequence(SEED)
    tasks = []
    for key, entry in counts.items():
        k = len(entry["motif"])
        full_rpk = sum(entry["experiment"].values()) / 4 ** k
        depths = [(1.0, np.nan)] + [(t / full_rpk, t) for t in TARGET_READS_PER_KMER
                                    if t < full_rpk and t >= args.min_reads_per_kmer]  # below the minimum the null estimate is unreliable
        for frac, target in depths:
            for rep in range(1 if frac == 1.0 else args.reps):
                tasks.append((key, entry, frac, target, rep, int(ss.spawn(1)[0].generate_state(1)[0])))
    t0 = time.time()
    if args.jobs > 1:
        with ProcessPoolExecutor(args.jobs) as ex:
            rows = list(ex.map(one_run, tasks, chunksize=4))
    else:
        rows = [one_run(t) for t in tasks]
    print(f"{len(rows)} runs in {time.time() - t0:.0f} s", flush=True)
    runs, s = summarize(pd.DataFrame(rows))
    runs.to_csv(OUT / "downsampling_runs.csv", index=False)
    s.to_csv(OUT / "downsampling_summary.csv", index=False)
    fails = (runs.error != "").sum()
    if fails:
        print(f"WARNING: {fails} runs failed; see the error column", flush=True)
    f = lambda r, m: f"{getattr(r, m + '_mean'):.2f} ({getattr(r, m + '_lo'):.2f}-{getattr(r, m + '_hi'):.2f})"
    lines = ["# Downsampling results (generated by run_downsampling.py)\n",
             "Mean (2.5-97.5% range over thinning replicates). AUC and top-n recall do not depend on any cutoff; BH = Benjamini-Hochberg q <= 0.05.\n",
             "| Enzyme | motif | target reads per k-mer | fraction | experimental reads | reads per k-mer | AUC | top-n recall | BH recall | BH precision | BH hits |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in s.itertuples():
        tgt = "full" if r.fraction == 1.0 else int(r.target_reads_per_kmer)
        lines.append(f"| {r.enzyme} | {r.motif} | {tgt} | {r.fraction:.3g} | {r.experiment_reads:,.0f} | {r.reads_per_kmer:,.0f} | "
                     f"{f(r, 'auc')} | {f(r, 'top_n_recall')} | {f(r, 'recall_bh')} | {f(r, 'precision_bh')} | {r.n_bh_mean:.1f} |")
    (OUT / "SUMMARY.md").write_text("\n".join(lines) + "\n")
    try:
        make_plot(s, OUT / "downsampling.png")
        make_curve_plot(runs, OUT / "downsampling_curves.png")
    except ImportError:
        pass


if __name__ == "__main__":
    main()
