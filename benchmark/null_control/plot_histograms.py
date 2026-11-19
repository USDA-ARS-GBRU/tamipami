#!/usr/bin/env python
"""
Histograms of the null (control vs control) z-score populations with TAMIPAMI's cut points marked.

Uses the cached 5-mer counts of the lab control libraries (results/lab_control_5mer.json, written by run_null_control.py),
so no FASTQ processing or bbmerge is needed. One panel per directed control pair (k = 5), plus one simulated null at the
AmaTnpB depth. Vertical lines: automatic cutoff (find_breakpoint, at most 50% selected) and the smallest z with BH q <= 0.05
and z > 0 (absent when there are no BH hits). Where the null is truly null, the BH line is absent and the automatic cutoff
still falls inside the noise: the automatic cutoff always splits the z-scores and is not a significance test.

Outputs: results/null_zscore_histograms.png, results/null_zscore_histogram_summary.csv
Usage: python benchmark/null_control/plot_histograms.py
"""
import itertools
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tamipami.pam import pamSeqExp  # noqa: E402

OUT = Path(__file__).resolve().parent / "results"
K = 5
lab = json.loads((OUT / "lab_control_5mer.json").read_text())
names = sorted(next(iter(lab.values()))["counts"])

EXCLUDED = {"RTW554_2"}  # partly digested; see README. Set to () to see the excluded RTW554 pairs.
panels = []
for lib in ("RTW554", "RTW574"):
    keys = [k for k in lab if lab[k]["library"] == lib and k not in EXCLUDED]
    for a, b in itertools.permutations(keys, 2):
        panels.append((f"{a} (control) vs {b} (cut)", lab[a]["counts"], lab[b]["counts"], lab[a]["orientation"]))
rng = np.random.default_rng(20260111)
comp = sum(np.array([lab[k]["counts"][m] for m in names], float) for k in lab if lab[k]["library"] == "RTW574")
p = (comp + 0.5) / (comp + 0.5).sum()
panels.append(("simulated null, 171,537 / 130,279 reads", dict(zip(names, rng.multinomial(171537, p))),
               dict(zip(names, rng.multinomial(130279, p))), "5prime"))

ncol = 3
nrow = -(-len(panels) // ncol)
fig, axes = plt.subplots(nrow, ncol, figsize=(12, 3.2 * nrow))
rows = []
for ax, (label, ctl, exp, pos) in zip(axes.ravel(), panels):
    obj = pamSeqExp(ctl=ctl, exp=exp, position=pos)
    t = obj.multikmerdict[K]
    z = t["zscore"].to_numpy()
    bh = t["is_statistically_cut"].to_numpy().astype(bool)
    auto = float(obj.limit_cutoff(K, obj.find_breakpoint(K), 0.5))
    ax.hist(z[~bh], bins=40, range=(min(z.min(), -4), max(z.max(), 6)), color="#9aa5b1", label=f"not significant (n={int((~bh).sum())})")
    if bh.any():
        ax.hist(z[bh], bins=40, range=(min(z.min(), -4), max(z.max(), 6)), color="#d1495b", label=f"BH q<=0.05 (n={int(bh.sum())})")
        ax.axvline(z[bh].min(), color="#1b7837", ls=":", lw=1.5, label=f"BH cutoff z={z[bh].min():.1f}")
    ax.axvline(auto, color="k", ls="--", lw=1.2, label=f"auto cutoff z={auto:.1f} ({int((z >= auto).sum())} selected)")
    ax.set_title(label, fontsize=8)
    ax.legend(fontsize=6.5)
    ax.set_xlabel("z-score (5-mers)")
    ax.set_ylabel("number of 5-mers")
    rows.append({"run": label, "n_5mers": len(z), "n_bh_hits": int(bh.sum()), "max_z": float(z.max()),
                 "auto_cutoff": auto, "n_auto_selected": int((z >= auto).sum())})
for ax in axes.ravel()[len(panels):]:
    ax.axis("off")
fig.suptitle("Null populations (no cleavage): z-score distributions with TAMIPAMI cut points", fontsize=10)
fig.tight_layout()
fig.savefig(OUT / "null_zscore_histograms.png", dpi=150)
pd.DataFrame(rows).to_csv(OUT / "null_zscore_histogram_summary.csv", index=False)
print(pd.DataFrame(rows).round(2).to_string(index=False))
