#!/usr/bin/env python
"""
Does the partly digested RTW554 control 2 affect the reported SpCas9 replicates?

RTW554 control 2 (LibraryRTW554_*_002) has about half the NGG (SpCas9 PAM) k-mer fraction of control 1 and no other change,
the signature of a partly cut library. The two SpCas9 experiments (SpyCas9_*_001, _002) are paired with controls
_001 and _002. This script counts the experiments (bbmerge, 5-mers, same as TAMIPAMI) and reports, for every
experiment/control pairing:
  * the fraction of reads whose PAM k-mer is NGG in each library,
  * NGG depletion = experiment fraction / control fraction (1 = no cutting; smaller = more cutting),
  * TAMIPAMI's selection at k = 3 (automatic cutoff and BH hits) and the NGG k-mers it recovers (GGG, TGG, AGG, CGG).
If the experiment/control assignments are not known, all four pairings are shown.

The tested k-mer set is NGG as the 3-mer 'xGG' read in the 3prime orientation (PAM follows the target): the 5-mer's first
three bases are the PAM-proximal ones, so 5-mers beginning with NGG are the NGG PAM set (as in the paper's SpCas9 logo).

Usage: python benchmark/null_control/spcas9_replicates.py   (bbmerge.sh on PATH)
Outputs: results/spcas9_replicates.csv, results/spcas9_experiment_5mer.json (cache), results/SPCAS9_REPLICATES.md
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tamipami.config import config  # noqa: E402
from tamipami.fastq import process  # noqa: E402
from tamipami.pam import pamSeqExp  # noqa: E402

OUT = Path(__file__).resolve().parent / "results"
FQ = REPO / "data/fastq"
sp = config["spacer_dict"]["RTW554"]
lab = json.loads((OUT / "lab_control_5mer.json").read_text())
cache = OUT / "spcas9_experiment_5mer.json"
if cache.exists():
    exps = json.loads(cache.read_text())
else:
    exps = {}
    for i in (1, 2):
        c, reads, det = process(str(FQ / f"SpyCas9_R1_00{i}.fastq.gz"), str(FQ / f"SpyCas9_R2_00{i}.fastq.gz"), 5, sp["spacer"], sp["orientation"])
        exps[f"SpyCas9_{i}"] = {"counts": c, "merged_reads": reads}
        print(f"counted SpyCas9 experiment {i}: {reads:,} merged reads", flush=True)
    cache.write_text(json.dumps(exps))

NGG = ("AGG", "CGG", "GGG", "TGG")
frac = lambda c: sum(v for k, v in c.items() if k[:3] in NGG) / sum(c.values())
libs = {"control 1": lab["RTW554_1"]["counts"], "control 2": lab["RTW554_2"]["counts"],
        "experiment 1": exps["SpyCas9_1"]["counts"], "experiment 2": exps["SpyCas9_2"]["counts"]}
print("NGG fraction:", {k: round(frac(v), 4) for k, v in libs.items()})

rows = []
for e in ("experiment 1", "experiment 2"):
    for c in ("control 1", "control 2"):
        obj = pamSeqExp(ctl=libs[c], exp=libs[e], position="3prime")
        t3 = obj.multikmerdict[3].set_index("kmers")
        auto = float(obj.limit_cutoff(3, obj.find_breakpoint(3), 0.5))
        bh = t3.index[t3["is_statistically_cut"].astype(bool)]
        ngg_z = t3.loc[list(NGG), "zscore"]
        rows.append({"experiment": e, "control": c, "ngg_frac_control": frac(libs[c]), "ngg_frac_experiment": frac(libs[e]),
                     "ngg_depletion_exp_over_ctl": frac(libs[e]) / frac(libs[c]), "k3_bh_hits": len(bh),
                     "k3_auto_selected": int((t3["zscore"] >= auto).sum()), "k3_auto_cutoff": auto,
                     "z_AGG": ngg_z["AGG"], "z_CGG": ngg_z["CGG"], "z_GGG": ngg_z["GGG"], "z_TGG": ngg_z["TGG"],
                     "ngg_all_bh": all(k in bh for k in NGG),
                     "k5_bh_hits": int(obj.multikmerdict[5]["is_statistically_cut"].sum())})
df = pd.DataFrame(rows)
df.to_csv(OUT / "spcas9_replicates.csv", index=False)
pd.set_option("display.width", 250)
print(df.round(3).to_string(index=False))
