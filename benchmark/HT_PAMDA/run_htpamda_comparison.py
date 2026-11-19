#!/usr/bin/env python
"""
Benchmark TAMIPAMI against HT-PAMDA (Walton et al., Science 2020).

For each enzyme (WT SpCas9, SpG, SpRY) HT-PAMDA yields one rate constant per
4-nt PAM. TAMIPAMI yields one z-score per 4-nt PAM for every
control-vs-timepoint comparison, so each enzyme has 1 HT-PAMDA ranking and 3
TAMIPAMI rankings (60 s, 480 s, 1920 s). Kendall's tau-b between the rankings
measures how concordant the two methods are: 3 enzymes x 3 timepoints = 9
comparisons.

Inputs
  --fastq-dir  demultiplexed single-end reads (65 nt, forward read only), from
               HT-PAMDA/fastqs/example_demux_out: expRW086_control_1.fastq.gz and
               expRW086_<enzyme>_pool_{10,11,12}_1.fastq.gz
  --rates      HT-PAMDA PAMDA_3_rates.csv (default: data/htpamda_rates_corrected.csv,
               from the HT-PAMDA `analysis-branch`, corrected normalization)

Both HT-PAMDA spacers are used. TAMIPAMI counts the PAM after each spacer (3prime
orientation) and the counts of the two spacers are summed. HT-PAMDA's per-spacer
log10 rates are averaged, as in its heatmaps.

Usage
  python run_htpamda_comparison.py [--fastq-dir DIR] [--rates CSV] [--out DIR]
"""
import argparse
import json
import logging
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import kendalltau, spearmanr

from tamipami.fastq import process
from tamipami.pam import pamSeqExp

HERE = Path(__file__).resolve().parent
DEFAULT_FASTQ_DIR = Path.home() / "Documents/repos/HT-PAMDA/fastqs/example_demux_out"

PAMLEN = 4
ORIENTATION = "3prime"
SPACERS = {
    "SPACER1": "GGGCACGGGCAGCTTGCCGG",
    "SPACER2": "GTCGCCCTCGAACTTCACCT",
}
# enzyme label -> (HT-PAMDA sample id, fastq prefix)
ENZYMES = {
    "SpCas9": ("sample_01", "expRW086_WT_SpCas9"),
    "SpG": ("sample_02", "expRW086_SpG"),
    "SpRY": ("sample_03", "expRW086_SpRY"),
}
# timepoint index in HT-PAMDA output (Raw_Counts_<n>) -> (fastq pool, seconds)
TIMEPOINTS = {1: (10, 60), 2: (11, 480), 3: (12, 1920)}


def count_sample(path: Path, cache: Path) -> dict:
    """Sum 4-mer PAM counts over both spacers; cached as JSON next to the results."""
    if cache.exists():
        return json.loads(cache.read_text())
    total = None
    reads = {}
    for name, spacer in SPACERS.items():
        counts, tot_reads, detected = process(str(path), None, PAMLEN, spacer, ORIENTATION)
        reads[name] = {"reads": tot_reads, "spacer_detected": detected}
        total = counts if total is None else {k: total[k] + v for k, v in counts.items()}
    out = {"counts": total, "reads": reads}
    cache.write_text(json.dumps(out))
    return out


def htpamda_scores(rates_csv: Path, sample: str) -> pd.Series:
    """Mean log10 rate constant across spacers for one enzyme, indexed by PAM."""
    df = pd.read_csv(rates_csv)
    df = df[df["Sample"] == sample]
    df = df.assign(log10k=np.log10(df["Rate_Constant_k"]))
    return df.groupby("PAM")["log10k"].mean().rename("htpamda_log10k")


def tau(a: pd.Series, b: pd.Series) -> dict:
    """Kendall tau-b (ties handled) and Spearman rho for two aligned series."""
    t = kendalltau(a, b, variant="b")
    s = spearmanr(a, b)
    return {
        "kendall_tau": t.statistic,
        "kendall_p": t.pvalue,
        "spearman_rho": s.statistic,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", type=Path, default=DEFAULT_FASTQ_DIR)
    ap.add_argument("--rates", type=Path, default=HERE / "data/htpamda_rates_corrected.csv")
    ap.add_argument("--out", type=Path, default=HERE / "results")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cachedir = args.out / "counts"
    cachedir.mkdir(exist_ok=True)
    logging.basicConfig(level=logging.WARNING)

    control_path = args.fastq_dir / "expRW086_control_1.fastq.gz"
    control = count_sample(control_path, cachedir / "control.json")

    rows, joined = [], []
    for enzyme, (sample, prefix) in ENZYMES.items():
        ht = htpamda_scores(args.rates, sample)
        for tp, (pool, seconds) in TIMEPOINTS.items():
            exp = count_sample(
                args.fastq_dir / f"{prefix}_pool_{pool}_1.fastq.gz",
                cachedir / f"{enzyme}_{seconds}s.json",
            )
            exp_obj = pamSeqExp(ctl=control["counts"], exp=exp["counts"], position=ORIENTATION)
            tp_df = exp_obj.multikmerdict[PAMLEN].set_index("kmers")
            both = pd.concat([ht, tp_df[["zscore", "diff"]]], axis=1, join="inner")
            both.insert(0, "timepoint_s", seconds)
            both.insert(0, "enzyme", enzyme)
            joined.append(both.reset_index(names="PAM"))
            row = {
                "enzyme": enzyme,
                "timepoint_s": seconds,
                "n_pams": len(both),
                **{f"zscore_{k}": v for k, v in tau(both["htpamda_log10k"], both["zscore"]).items()},
                "diff_kendall_tau": tau(both["htpamda_log10k"], both["diff"])["kendall_tau"],
                "htpamda_tied_fraction": 1 - both["htpamda_log10k"].nunique() / len(both),
                "exp_reads": sum(r["reads"] for r in exp["reads"].values()),
                "exp_spacer_detected": sum(r["spacer_detected"] for r in exp["reads"].values()),
            }
            rows.append(row)
            print(f"{enzyme:7s} {seconds:5d}s  tau={row['zscore_kendall_tau']:.3f}  "
                  f"rho={row['zscore_spearman_rho']:.3f}  n={row['n_pams']}")

    summary = pd.DataFrame(rows)
    summary.to_csv(args.out / "kendall_tau_summary.csv", index=False)
    pd.concat(joined).to_csv(args.out / "paired_scores.csv", index=False)
    print(f"\nWrote {args.out}/kendall_tau_summary.csv and paired_scores.csv")
    make_figure(pd.concat(joined), summary, args.out / "htpamda_vs_tamipami.png")


def make_figure(paired: pd.DataFrame, summary: pd.DataFrame, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(3, 3, figsize=(10, 9), sharex="row", sharey="col")
    for i, enzyme in enumerate(ENZYMES):
        for j, (_, (_, seconds)) in enumerate(TIMEPOINTS.items()):
            ax = axes[i, j]
            d = paired[(paired.enzyme == enzyme) & (paired.timepoint_s == seconds)]
            t = summary[(summary.enzyme == enzyme) & (summary.timepoint_s == seconds)].iloc[0]
            ax.scatter(d["htpamda_log10k"], d["zscore"], s=8, alpha=0.6)
            ax.set_title(f"{enzyme}, {seconds} s: tau = {t.zscore_kendall_tau:.2f}", fontsize=10)
            if j == 0:
                ax.set_ylabel("TAMIPAMI z-score")
            if i == 2:
                ax.set_xlabel("HT-PAMDA mean log10 k")
    fig.tight_layout()
    fig.savefig(path, dpi=150)


if __name__ == "__main__":
    main()
