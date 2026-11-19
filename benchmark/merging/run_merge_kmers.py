#!/usr/bin/env python
"""
Per-k-mer paired comparison of merging strategies against raw R1, and scores that match what TAMIPAMI reports.

Reads the counts cached by run_merge_params.py (results/param_counts.json), so nothing is recounted. For each experiment and strategy,
at the motif's own k, TAMIPAMI is run and these are reported against the published motif (same truth sets as run_merge_params.py):

  ROC AUC          z-scores of motif k-mers against the rest (cutoff-free; insensitive to how rare the motif is)
  AUPRC            average precision of the same ranking; its baseline is the motif's share of all k-mers, so it rewards putting motif
                   k-mers at the very top, which is what a cutoff does
  default cutoff   the k-mers TAMIPAMI would select (automatic breakpoint, capped at the top 50%): precision, recall, F1
  BH               the k-mers with BH-adjusted p < 0.05: precision, recall, F1

Paired comparison with raw R1, per k-mer: delta z = z(strategy) - z(raw R1) for the same k-mer. Reported: mean delta z for motif and
non-motif k-mers (a strategy that helps should raise the first more than the second), the number of k-mers whose z moves by more than
1, and a paired bootstrap over k-mers (1000 draws) of the change in AUC and in AUPRC with a 95% interval. An interval that includes 0
means that strategy cannot be told apart from raw R1 on this library. Bootstrapping k-mers captures noise in which k-mers are
sampled, not noise in the reads, so intervals are if anything too narrow.

Thinned scores (--reps) use the same matched depth as run_merge_params.py.

Note on truth: k-mers outside the published motif that are truly weakly recognized count as false positives here, so precision and AUPRC
have a ceiling below 1 for some enzymes (AsCas12a and LbCas12a especially). Compare strategies to each other, not to 1.

Usage:  python benchmark/merging/run_merge_kmers.py [--reps 10]
Outputs in results/: kmer_scores.csv, kmer_deltas.csv (per-k-mer z by strategy), SUMMARY_kmers.md, merge_kmers.png
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_merging_benchmark as rmb  # noqa: E402
from run_merge_params import thin  # noqa: E402

REPO, OUT = rmb.REPO, rmb.OUT
REF = "R1 raw"


def auc_ap(z, is_t):
    """ROC AUC (rank-sum, ties averaged) and average precision for scores z and boolean truth."""
    z = np.asarray(z, float)
    n1, n0 = int(is_t.sum()), int((~is_t).sum())
    auc = (pd.Series(z).rank().to_numpy()[is_t].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)
    order = np.argsort(-z, kind="stable")
    hit = is_t[order]
    prec = np.cumsum(hit) / np.arange(1, len(hit) + 1)
    return float(auc), float(prec[hit].mean())


def prf(selected, is_t):
    tp = int((selected & is_t).sum())
    p = tp / max(1, int(selected.sum()))
    r = tp / max(1, int(is_t.sum()))
    return p, r, (2 * p * r / (p + r) if p + r else 0.0)


def run_tamipami(ctl, exp, orientation, mk, truth):
    from tamipami.pam import pamSeqExp
    obj = pamSeqExp(ctl=ctl, exp=exp, position=orientation)
    t = obj.multikmerdict[mk].set_index("kmers")
    z = t.zscore.to_numpy(float)
    is_t = np.isin(t.index.to_numpy(), list(truth))
    auc, ap = auc_ap(z, is_t)
    cut = obj.limit_cutoff(mk, obj.find_breakpoint(length=mk))
    sel_default = z >= cut
    sel_bh = t.is_statistically_cut.to_numpy(bool)
    out = {"auc": auc, "auprc": ap, "n_default": int(sel_default.sum()), "n_bh": int(sel_bh.sum())}
    for tag, sel in (("default", sel_default), ("bh", sel_bh)):
        p, r, f = prf(sel, is_t)
        out.update({f"{tag}_precision": p, f"{tag}_recall": r, f"{tag}_f1": f})
    return out, pd.Series(z, index=t.index), is_t


def paired_bootstrap(z_ref, z_s, is_t, rng, n=1000):
    d_auc, d_ap = [], []
    idx_t, idx_n = np.flatnonzero(is_t), np.flatnonzero(~is_t)
    for _ in range(n):
        i = np.concatenate([rng.choice(idx_t, len(idx_t)), rng.choice(idx_n, len(idx_n))])
        a0, p0 = auc_ap(z_ref[i], is_t[i])
        a1, p1 = auc_ap(z_s[i], is_t[i])
        d_auc.append(a1 - a0)
        d_ap.append(p1 - p0)
    return np.percentile(d_auc, [2.5, 97.5]), np.percentile(d_ap, [2.5, 97.5])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--reps", type=int, default=10, help="thinning replicates at matched depth (0 = skip)")
    args = ap.parse_args()
    from tamipami.config import config
    store = {tuple(d["key"].split("|")): d for d in json.loads((OUT / "param_counts.json").read_text())}
    strategies = list(dict.fromkeys(s for _, s in store))
    meta = pd.read_csv(REPO / "data/metadata/experiments.csv", encoding="utf-8-sig")
    meta = meta[~meta.cont1.isin(rmb.EXCLUDED_CONTROLS)]
    rng = np.random.default_rng(20261119)
    rows, kdelta = [], []
    for r in meta.to_dict("records"):
        sp = config["spacer_dict"][r["Control Library"]]
        enzyme = rmb.DISPLAY_NAMES.get(r["Enzyme"], r["Enzyme"])
        truth = set().union(*(rmb.motif_kmers(m) for m in rmb.TRUTH_MOTIFS.get(r["Enzyme"], [r["PAM_TAM"]])))
        mk = len(r["PAM_TAM"])
        c = {n: store[(r["cont1"], n)] for n in strategies}
        e = {n: store[(r["exp1"], n)] for n in strategies}
        match_c = min(d["counted"] for d in c.values())
        match_e = min(d["counted"] for d in e.values())
        zs = {}
        for n in strategies:
            res, z, is_t = run_tamipami(c[n]["counts"], e[n]["counts"], sp["orientation"], mk, truth)
            zs[n] = z
            row = {"experiment": r["Experiment"], "enzyme": enzyme, "k": mk, "strategy": n, "n_motif_kmers": int(is_t.sum()),
                   "n_kmers": len(is_t), "auprc_baseline": is_t.mean(), **{f"{k}_native": v for k, v in res.items()}}
            if args.reps:
                reps = [run_tamipami(thin(c[n]["counts"], match_c, rng), thin(e[n]["counts"], match_e, rng), sp["orientation"], mk, truth)[0]
                        for _ in range(args.reps)]
                for k in res:
                    v = np.array([x[k] for x in reps], float)
                    row[f"{k}_matched"] = v.mean()
                    row[f"{k}_matched_sd"] = v.std(ddof=1)
            rows.append(row)
        zr = zs[REF].to_numpy()
        for n in strategies:
            row = next(x for x in rows if x["experiment"] == r["Experiment"] and x["strategy"] == n)
            dz = zs[n].to_numpy() - zr
            row.update({"mean_dz_motif": dz[is_t].mean(), "mean_dz_other": dz[~is_t].mean(), "sd_dz": dz.std(ddof=1),
                        "kmers_dz_gt1": int((np.abs(dz) > 1).sum())})
            if n == REF:
                row.update({"dAUC_lo": 0.0, "dAUC_hi": 0.0, "dAUPRC_lo": 0.0, "dAUPRC_hi": 0.0})
            else:
                (a_lo, a_hi), (p_lo, p_hi) = paired_bootstrap(zr, zs[n].to_numpy(), is_t, rng)
                row.update({"dAUC_lo": a_lo, "dAUC_hi": a_hi, "dAUPRC_lo": p_lo, "dAUPRC_hi": p_hi})
            kdelta.append(pd.DataFrame({"experiment": r["Experiment"], "enzyme": enzyme, "strategy": n, "kmer": zs[n].index,
                                        "is_motif": is_t, "z": zs[n].to_numpy(), "dz_vs_raw_R1": dz}))
        print(f"  done {enzyme}", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "kmer_scores.csv", index=False)
    pd.concat(kdelta).to_csv(OUT / "kmer_deltas.csv", index=False)
    write_summary(df)
    try:
        make_plot(df, OUT / "merge_kmers.png")
    except ImportError:
        pass


def write_summary(df):
    L = ["# Per-k-mer comparison against raw R1 (generated by run_merge_kmers.py)\n",
         "Scores at the motif's k. ΔAUC / ΔAUPRC = strategy minus raw R1 on the same libraries, native depth, with a 95% paired bootstrap "
         "interval over k-mers: an interval spanning 0 means no detectable difference. Mean Δz = change in z-score per k-mer (a helpful "
         "strategy raises motif k-mers more than the rest). F1 is for the k-mers TAMIPAMI would select by default (automatic cutoff) "
         "and for BH p < 0.05, native depth; matched = mean over thinned replicates.\n"]
    for enz, g in df.groupby("enzyme", sort=False):
        g = g.reset_index(drop=True)
        ref = g[g.strategy == REF].iloc[0]
        L += [f"\n## {enz} (k = {int(g.k.iloc[0])}; {int(g.n_motif_kmers.iloc[0])} of {int(g.n_kmers.iloc[0])} k-mers in the motif, AUPRC baseline {g.auprc_baseline.iloc[0]:.3f})\n",
              "| Strategy | AUC | ΔAUC [95% CI] | AUPRC | ΔAUPRC [95% CI] | F1 default | F1 BH | mean Δz motif / other | k-mers \\|Δz\\|>1 |",
              "|---|---|---|---|---|---|---|---|---|"]
        for r in g.itertuples():
            if r.strategy == REF:
                d_auc = d_ap = "(reference)"
            else:
                d_auc = f"{r.auc_native - ref.auc_native:+.4f} [{r.dAUC_lo:+.4f}, {r.dAUC_hi:+.4f}]"
                d_ap = f"{r.auprc_native - ref.auprc_native:+.4f} [{r.dAUPRC_lo:+.4f}, {r.dAUPRC_hi:+.4f}]"
            L.append(f"| {r.strategy} | {r.auc_native:.4f} | {d_auc} | {r.auprc_native:.4f} | {d_ap} | {r.default_f1_native:.3f} | "
                     f"{r.bh_f1_native:.3f} | {r.mean_dz_motif:+.3f} / {r.mean_dz_other:+.3f} | {r.kmers_dz_gt1} |")
        if "auprc_matched" in g:
            L += ["", "Matched depth (mean ± SD over replicate thinnings):\n",
                  "| Strategy | AUC | AUPRC | F1 default | F1 BH |", "|---|---|---|---|---|"]
            for r in g.itertuples():
                L.append(f"| {r.strategy} | {r.auc_matched:.4f} ± {r.auc_matched_sd:.4f} | {r.auprc_matched:.4f} ± {r.auprc_matched_sd:.4f} | "
                         f"{r.default_f1_matched:.3f} ± {r.default_f1_matched_sd:.3f} | {r.bh_f1_matched:.3f} ± {r.bh_f1_matched_sd:.3f} |")
    (OUT / "SUMMARY_kmers.md").write_text("\n".join(L) + "\n")


def make_plot(df, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    enz = list(dict.fromkeys(df.enzyme))
    fig, axes = plt.subplots(2, 3, figsize=(16, 8), squeeze=False)
    for a, e in zip(axes.ravel(), enz):
        g = df[(df.enzyme == e) & (df.strategy != REF)].reset_index(drop=True)
        ref = df[(df.enzyme == e) & (df.strategy == REF)].iloc[0]
        y = np.arange(len(g))
        d = g.auprc_native - ref.auprc_native
        a.errorbar(d, y, xerr=[d - g.dAUPRC_lo, g.dAUPRC_hi - d], fmt="o", color="#444444", capsize=2)
        a.axvline(0, color="#999999", lw=0.8)
        a.set_yticks(y, g.strategy, fontsize=7)
        a.invert_yaxis()
        a.set_title(f"{e} (k = {int(g.k.iloc[0])})", fontsize=10)
        a.set_xlabel("change in AUPRC vs raw R1 (95% paired bootstrap)")
    for a in axes.ravel()[len(enz):]:
        a.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=300)


if __name__ == "__main__":
    main()
