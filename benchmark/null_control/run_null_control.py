#!/usr/bin/env python
"""
Null controls: false-positive rate of TAMIPAMI's Benjamini-Hochberg (BH) significance call when nothing is cleaved.

A false positive is a k-mer with BH q <= 0.05 and z > 0 in a comparison where no cleavage occurred.

A. Real null. The lab's independent uncut control libraries are sequenced runs of the same library: RTW554 (SpCas9, 3prime;
   2 controls) and RTW574 (5prime, Cas12/TnpB; 3 controls, one at about the depth of the AmaTnpB experiment). One control is
   treated as the "control" and another as the "cut" library, in both directions. Paired reads are merged with bbmerge, as in the
   TAMIPAMI workflow. Run at k = 3, 4 and 5; the 3- and 4-mer tables are derived from 5-mer counts, as in TAMIPAMI.
B. Simulated null. Control and experiment are drawn independently (multinomial) from the SAME composition, the pooled lab RTW574
   control composition (5-mers), at chosen depths. This is a global null with counting noise only, repeated many times.

Per run and k it reports the number of k-mers called statistically depleted, the false-positive rate (count / k-mers), the largest
z-score and, for transparency, how many k-mers TAMIPAMI's AUTOMATIC cutoff would select. The automatic cutoff splits the z-scores
into two groups by construction and is not a significance test; the BH call is.

Usage (bbmerge.sh must be on PATH, e.g. the conda environment from conda-requirements.txt):
    python benchmark/null_control/run_null_control.py [--fastq-dir data/fastq] [--reps 500]
Outputs: benchmark/null_control/results/*.csv, lab_control_5mer.json (cached 5-mer counts of the controls)
"""
import argparse
import itertools
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from tamipami.config import config  # noqa: E402
from tamipami.fastq import process  # noqa: E402
from tamipami.pam import pamSeqExp  # noqa: E402

OUT = Path(__file__).resolve().parent / "results"
SEED = 20260111  # fixed, so reruns are identical
KS = (5, 4, 3)
# Excluded from the null summary. RTW554 control 2 is about 50% depleted of NGG (SpCas9 PAM) k-mers relative to control 1 and
# every other k-mer is unchanged, the signature of a partly digested library, not of an uncut control (see README and
# spcas9_replicates.py). Its counts stay in the cache and its pairs are written to results/null_excluded_pairs.csv.
EXCLUDED_CONTROLS = {"RTW554_2"}
LAB_CONTROLS = {  # library -> control FASTQ pairs (independent sequencing runs of the uncut library)
    "RTW554": ["LibraryRTW554_{}_001.fastq.gz", "LibraryRTW554_{}_002.fastq.gz"],
    "RTW574": ["LibraryRTW574_{}_001.fastq.gz", "LibraryRTW574_{}_002.fastq.gz", "LibraryRTW574_{}_003.fastq.gz"],
}
SCENARIOS = [  # (label, control read pairs, experimental read pairs); the first matches the AmaTnpB experiment
    ("AmaTnpB depth: 171,537 control / 130,279 experimental", 171537, 130279),
    ("higher depth: 268,471 / 162,046", 268471, 162046),
    ("low depth: 20,000 / 10,000", 20000, 10000),
]


def kmers(k):
    return ["".join(p) for p in itertools.product("ACGT", repeat=k)]


def lab_control_counts(fastq_dir):
    """5-mer counts of each lab control library (paired reads merged with bbmerge); cached."""
    cache = OUT / "lab_control_5mer.json"
    if cache.exists():
        return json.loads(cache.read_text())
    res = {}
    for lib, files in LAB_CONTROLS.items():
        sp = config["spacer_dict"][lib]
        for i, pat in enumerate(files, 1):
            r1, r2 = fastq_dir / pat.format("R1"), fastq_dir / pat.format("R2")
            counts, reads, detected = process(str(r1), str(r2), 5, sp["spacer"], sp["orientation"])
            res[f"{lib}_{i}"] = {"library": lib, "orientation": sp["orientation"], "counts": counts,
                                 "merged_reads": reads, "spacer_detected": detected}
            print(f"counted {lib} control {i}: {reads:,} merged reads, {sum(counts.values()):,} with a 5-mer", flush=True)
    cache.write_text(json.dumps(res))
    return res


def evaluate(ctl, exp, label, extra, position):
    """TAMIPAMI on a control/experiment pair of 5-mer counts; one row per k."""
    obj = pamSeqExp(ctl=ctl, exp=exp, position=position)
    rows = []
    for k in KS:
        t = obj.multikmerdict[k]
        z = t["zscore"].to_numpy()
        cut = t["is_statistically_cut"].to_numpy().astype(bool)
        auto = obj.limit_cutoff(k, obj.find_breakpoint(k), 0.5)
        rows.append({**extra, "run": label, "k": k, "n_kmers": len(t), "n_bh_hits": int(cut.sum()),
                     "false_positive_rate": cut.sum() / len(t), "max_z": float(z.max()),
                     "min_bh_q": float(t["p_adjust_BH"].min()), "n_auto_selected": int((z >= auto).sum()),
                     "auto_cutoff": float(auto)})
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", type=Path, default=REPO / "data/fastq")
    ap.add_argument("--reps", type=int, default=500, help="simulated replicates per depth scenario")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    # ---- A. real null: independent lab control libraries ------------------------------------------
    lab = lab_control_counts(args.fastq_dir)
    rows, excluded = [], []
    for lib in LAB_CONTROLS:
        keys = [k for k in lab if lab[k]["library"] == lib]
        for a, b in itertools.permutations(keys, 2):  # both directions
            ctl, exp = lab[a]["counts"], lab[b]["counts"]
            if a in EXCLUDED_CONTROLS or b in EXCLUDED_CONTROLS:
                excluded += evaluate(ctl, exp, f"{a} (control) vs {b} (cut)",
                                     {"library": lib, "orientation": lab[a]["orientation"],
                                      "control_reads": sum(ctl.values()), "experiment_reads": sum(exp.values())}, lab[a]["orientation"])
                continue
            rows += evaluate(ctl, exp, f"{a} (control) vs {b} (cut)",
                             {"library": lib, "orientation": lab[a]["orientation"],
                              "control_reads": sum(ctl.values()), "experiment_reads": sum(exp.values())}, lab[a]["orientation"])
    real = pd.DataFrame(rows)
    real.to_csv(OUT / "null_real_lab_controls.csv", index=False)
    pd.DataFrame(excluded).to_csv(OUT / "null_excluded_pairs.csv", index=False)
    print(real[["run", "k", "n_kmers", "control_reads", "experiment_reads", "n_bh_hits", "max_z", "n_auto_selected"]].to_string(index=False))

    # ---- B. simulated null, composition of the lab RTW574 control library ------------------------------
    names5 = kmers(5)
    comp = np.zeros(len(names5))
    for k in lab:
        if lab[k]["library"] == "RTW574":
            comp += np.array([lab[k]["counts"][m] for m in names5], float)
    p5 = (comp + 0.5) / (comp + 0.5).sum()
    rng = np.random.default_rng(SEED)
    sim = []
    for sname, nc, ne in SCENARIOS:
        t0 = time.time()
        for r in range(args.reps):
            ctl = dict(zip(names5, rng.multinomial(nc, p5)))
            exp = dict(zip(names5, rng.multinomial(ne, p5)))
            sim += evaluate(ctl, exp, f"rep{r}", {"scenario": sname, "control_reads": nc, "experiment_reads": ne}, "5prime")
        print(f"{sname}: {args.reps} replicates in {time.time() - t0:.0f} s", flush=True)
    sim = pd.DataFrame(sim)
    sim.to_csv(OUT / "null_simulated_runs.csv", index=False)
    g = sim.groupby(["scenario", "k"], sort=False).agg(
        replicates=("run", "count"), n_kmers=("n_kmers", "first"),
        mean_false_positives=("n_bh_hits", "mean"), max_false_positives=("n_bh_hits", "max"),
        frac_replicates_with_any=("n_bh_hits", lambda x: (x > 0).mean()),
        mean_false_positive_rate=("false_positive_rate", "mean"),
        mean_n_auto_selected=("n_auto_selected", "mean")).reset_index()
    g.to_csv(OUT / "null_simulated_summary.csv", index=False)
    print(g.round(4).to_string(index=False))
    write_summary(real, g)


def write_summary(real, sim):
    f = lambda r, k, c: r.loc[k, c]
    lines = ["# Null control results (generated by run_null_control.py)\n",
             "## Real null: independent lab control libraries, one as control and one as the cut library\n",
             "Hits = k-mers with BH q <= 0.05 and z > 0. Auto = k-mers the automatic cutoff would select (not a significance test).",
             "RTW554 control 2 is excluded (partly digested; see README), leaving RTW554 with one control and no usable pair.\n",
             "| Control (as control) vs. control (as cut) | reads | k=5 hits (max z) | k=4 hits (max z) | k=3 hits (max z) | auto-selected k=5 / 4 / 3 |",
             "|---|---|---|---|---|---|"]
    for run, g in real.groupby("run", sort=False):
        g = g.set_index("k")
        lines.append(f"| {run} | {int(g.loc[5].control_reads):,} / {int(g.loc[5].experiment_reads):,} | " + " | ".join(
            f"{int(g.loc[k].n_bh_hits)} ({g.loc[k].max_z:.1f})" for k in (5, 4, 3)) + " | "
            + " / ".join(str(int(g.loc[k].n_auto_selected)) for k in (5, 4, 3)) + " |")
    nd = real.groupby("run").n_bh_hits.sum()
    lines += [f"\nDirected pairs: {len(nd)}; pairs with at least one hit at any k: {int((nd > 0).sum())}.\n",
              "## Simulated null: independent draws from the lab RTW574 control composition (counting noise only)\n",
              "| Scenario | k | k-mers | replicates | mean false positives | max | fraction of replicates with any | mean FPR |",
              "|---|---|---|---|---|---|---|---|"]
    for r in sim.itertuples():
        lines.append(f"| {r.scenario} | {r.k} | {r.n_kmers} | {r.replicates} | {r.mean_false_positives:.3f} | "
                     f"{r.max_false_positives} | {r.frac_replicates_with_any:.3f} | {r.mean_false_positive_rate:.5f} |")
    (OUT / "SUMMARY.md").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
