#!/usr/bin/env python
"""
What does BBMerge's error correction change? (same reads, with and without correction)

TAMIPAMI merges each read pair with BBMerge before counting PAM/TAM k-mers. Where the two reads overlap, BBMerge resolves
disagreements by base quality, so the merged read carries fewer sequencing errors than either read. Comparing the merged
analysis with a single-read analysis confounds three things: error correction, the pairs BBMerge cannot merge (dropped), and the
longer merged read. This benchmark removes the first confound by analyzing exactly the same read pairs two ways. For each
library, BBMerge (with TAMIPAMI's settings) is run once, and only pairs that were merged are used:

  raw R1        the original forward read of the merged pairs (no correction)
  corrected R1  the merged read cut to the length of R1, i.e. the same forward read after BBMerge's error correction

Both are counted the way tamipami.fastq.count_pam_stream counts (reverse complement, find spacer, take the PAM/TAM).
Per library it reports pairs, merged pairs, reads changed by correction, spacer detections ("sites detected") and counted PAMs.
Per experiment and k (3, 4 and 5; the 3- and 4-mer tables are derived from the 5-mer counts exactly as TAMIPAMI does) it
compares corrected R1 with raw R1: change in PAM counts, total-variation distance of the PAM composition, median and
95th-percentile absolute log2 fold change of k-mer proportions, rank agreement (Spearman) of the z-scores, overlap (Jaccard) of
the significant (BH) and automatically selected k-mers, and recovery of the published motif. The reads are identical, so there
is no sampling noise: every difference comes from the corrected bases.

Usage (bbmerge.sh on PATH, e.g. the conda environment from conda-requirements.txt):
    python benchmark/merging/run_merging_benchmark.py [--fastq-dir data/fastq] [--jobs 4]
Counts are cached in results/library_counts.json. Outputs in benchmark/merging/results/:
library_stats.csv, merge_comparison.csv, SUMMARY.md, merging.png
"""
import argparse
import gzip
import itertools
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

OUT = Path(__file__).resolve().parent / "results"
KS = (3, 4, 5)
VARIANTS = ("raw R1", "corrected R1")
REF = "raw R1"
# RTW554 control 2 (partly digested) is not used, so SpCas9 experiment 2 is left out (see benchmark/null_control/README.md)
EXCLUDED_CONTROLS = {"LibraryRTW554_R1_002.fastq.gz"}
DISPLAY_NAMES = {"SpyCas9": "SpCas9"}
TRUTH_MOTIFS = {"AsCas12a": ["TTTV", "GTTV", "GCTV"]}  # as in benchmark/downsampling
IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "N": "[ACGT]", "V": "[ACG]"}
RC = str.maketrans("ACGTN", "TGCAN")


def kmers(k):
    return ["".join(p) for p in itertools.product("ACGT", repeat=k)]


def motif_kmers(motif):
    import re
    rx = re.compile("".join(IUPAC[c] for c in motif) + "$")
    return {m for m in kmers(len(motif)) if rx.match(m)}


def pam_from_read(seq, spacer, pamlen, orientation):
    """Same logic as tamipami.fastq.count_pam_stream for one read as it appears in the FASTQ.

    count_pam_stream reverse-complements every read before searching for the spacer (R1 has the library's forward orientation, so
    it is searched as its reverse complement). Returns (spacer found, PAM/TAM or None)."""
    seqstr = seq.upper().translate(RC)[::-1]
    start = seqstr.find(spacer)
    if start == -1:
        return False, None
    if orientation == "5prime":
        pamstart = start - pamlen
        return True, (seqstr[pamstart:start] if pamstart >= 0 else None)
    end = start + len(spacer)
    return True, seqstr[end:end + pamlen]


def read_fastq(path):
    """Yield (id, sequence) from a FASTQ file; the id is the first word of the header without a trailing /1 or /2."""
    with gzip.open(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 0:
                name = line[1:].split()[0]
                if name.endswith(("/1", "/2")):
                    name = name[:-2]
            elif i % 4 == 1:
                yield name, line.strip()


def count_pairs(f1, f2, spacer, pamlen, orientation, with_merged=False):
    """BBMerge once (TAMIPAMI's settings); count raw R1, corrected R1 and the merged read for the merged pairs only."""
    import os
    import tempfile
    from tamipami.fastq import _safe_link, merge_reads_stream
    merged = {}
    with tempfile.TemporaryDirectory(prefix="merging_bench_") as linkdir, tempfile.TemporaryFile(mode="w+") as err:
        proc = merge_reads_stream(_safe_link(f1, linkdir, "in1"), _safe_link(f2, linkdir, "in2"), stderr=err)
        try:
            for i, line in enumerate(proc.stdout):
                if i % 4 == 0:
                    name = line[1:].split()[0]
                    name = name[:-2] if name.endswith(("/1", "/2")) else name
                elif i % 4 == 1:
                    merged[name] = line.strip()
        finally:
            proc.stdout.close()
            if proc.wait() != 0:
                err.seek(0)
                raise RuntimeError(f"bbmerge failed: {err.read()[-500:]}")
    variants = VARIANTS + (("merged",) if with_merged else ())  # the merged read is only used by the selftest
    out = {v: {"counts": {k: 0 for k in kmers(pamlen)}, "detections": 0} for v in variants}
    st = {"read_pairs": 0, "matched": 0, "reads_changed": 0, "pam_calls_changed": 0, "spacer_both": 0, "spacer_corrected_only": 0,
          "spacer_raw_only": 0, "spacer_n": 0, "spacer_corrected": 0}
    for k in KS:
        st[f"pam{k}_n"] = 0
        st[f"pam{k}_corrected"] = 0
    flank = 15  # bases shown on each side of the spacer in the per-base profile
    prof_n = [0] * (len(spacer) + 2 * flank)
    prof_c = [0] * (len(spacer) + 2 * flank)
    prof_b = [[0, 0, 0, 0] for _ in prof_n]  # base counts (A, C, G, T) of the corrected read at each position: diversity shows random versus fixed positions
    base_index = {"A": 0, "C": 1, "G": 2, "T": 3}
    for name, r1 in read_fastq(f1):
        st["read_pairs"] += 1
        m = merged.get(name)
        if m is None:
            continue
        st["matched"] += 1
        corrected = m[:len(r1)].upper()
        raw = r1.upper()
        L = len(corrected)
        diff = [j for j in range(L) if corrected[j] != raw[j]]
        st["reads_changed"] += bool(diff)
        calls = {}
        for v, seq in tuple(zip(VARIANTS, (r1, corrected))) + ((("merged", m),) if with_merged else ()):
            found, pam = pam_from_read(seq, spacer, pamlen, orientation)
            calls[v] = (found, pam)
            if found:
                out[v]["detections"] += 1
            if pam in out[v]["counts"]:
                out[v]["counts"][pam] += 1
        st["pam_calls_changed"] += calls["raw R1"] != calls["corrected R1"]
        fr, fc = calls["raw R1"][0], calls["corrected R1"][0]
        st["spacer_both"] += fr and fc
        st["spacer_corrected_only"] += fc and not fr
        st["spacer_raw_only"] += fr and not fc
        if not fc:
            continue
        # where BBMerge changed a base, in the frame of the searched (reverse-complemented) read; windows from the corrected read
        searched = corrected.translate(RC)[::-1]
        start = searched.find(spacer)
        end = start + len(spacer)
        changed = {L - 1 - j for j in diff}
        for q in range(len(prof_n)):  # position q is q - flank bases from the spacer start, in the searched (reverse-complemented) frame
            i = start - flank + q
            if 0 <= i < L:
                prof_n[q] += 1
                prof_c[q] += i in changed
                if searched[i] in base_index:
                    prof_b[q][base_index[searched[i]]] += 1
        st["spacer_n"] += 1
        st["spacer_corrected"] += any(start <= i < end for i in changed)
        for k in KS:
            lo, hi = (start - k, start) if orientation == "5prime" else (end, end + k)
            if lo < 0 or hi > L:
                continue
            st[f"pam{k}_n"] += 1
            st[f"pam{k}_corrected"] += any(lo <= i < hi for i in changed)
    st["merged_pairs"] = len(merged)
    st = {k: int(v) for k, v in st.items()}
    st["profile_n"], st["profile_corrected"], st["profile_bases"] = prof_n, prof_c, prof_b
    return out, st


def count_task(args):
    """Count one library (a read-pair file set). Returns one JSON-able dict per variant."""
    f1, f2, spacer, orientation = args
    t0 = time.time()
    out, info = count_pairs(f1, f2, spacer, 5, orientation)
    sec = time.time() - t0
    return [{"key": f"{Path(f1).name}|{v}", "variant": v, "counts": out[v]["counts"], "detections": out[v]["detections"],
             "counted": sum(out[v]["counts"].values()), "seconds": sec, **info} for v in VARIANTS]


def selftest(fastq_dir):
    """The per-read counter must reproduce TAMIPAMI's own counts: R1 against count_pam_stream, merged against process()."""
    from tamipami.config import config
    from tamipami.fastq import count_pam_stream, process
    f1 = fastq_dir / "sample1k_LibraryRTW574_R1_003.fastq.gz"
    f2 = fastq_dir / "sample1k_LibraryRTW574_R2_003.fastq.gz"
    if not (f1.exists() and f2.exists()):
        print("selftest skipped (no sample1k pair)")
        return
    sp = config["spacer_dict"]["RTW574"]
    out, info = count_pairs(str(f1), str(f2), sp["spacer"], 5, sp["orientation"], with_merged=True)
    ref = process(str(f1), str(f2), 5, sp["spacer"], sp["orientation"])
    assert info["matched"] == info["merged_pairs"], f"read ids do not match between R1 and merged reads: {info}"
    assert out["merged"]["counts"] == ref[0] and out["merged"]["detections"] == ref[2], "merged counts differ from tamipami.fastq.process"
    print(f"selftest ok: {info}")


def spearman(a, b):
    return float(pd.Series(a).rank().corr(pd.Series(b).rank()))


def compare(exp_row, libs, orientation):
    """TAMIPAMI for each variant of one experiment, compared with the raw-R1 analysis of the same reads, at k = 3, 4, 5."""
    from tamipami.pam import MAX_SELECTED_FRACTION, pamSeqExp
    enzyme = DISPLAY_NAMES.get(exp_row["Enzyme"], exp_row["Enzyme"])
    motifs = TRUTH_MOTIFS.get(exp_row["Enzyme"], [exp_row["PAM_TAM"]])
    truth = set().union(*(motif_kmers(m) for m in motifs))
    mk = len(exp_row["PAM_TAM"])
    tables, autos = {}, {}
    for v in VARIANTS:
        obj = pamSeqExp(ctl=libs[(exp_row["cont1"], v)]["counts"], exp=libs[(exp_row["exp1"], v)]["counts"], position=orientation)
        for k in KS:
            tables[(v, k)] = obj.multikmerdict[k].set_index("kmers")
            autos[(v, k)] = obj.limit_cutoff(k, obj.find_breakpoint(k), MAX_SELECTED_FRACTION)
    jac = lambda a, b: len(a & b) / len(a | b) if (a | b) else np.nan
    rows = []
    for k in KS:
        base = tables[(REF, k)]
        bh_r = set(base.index[base.is_statistically_cut.astype(bool)])
        sel_r = set(base.index[base.zscore >= autos[(REF, k)]])
        for v in VARIANTS:
            if v == REF:
                continue
            t = tables[(v, k)].loc[base.index]
            row = {"experiment": exp_row["Experiment"], "enzyme": enzyme, "k": k, "variant": v,
                   "ctl_counted_vs_raw": t.ctl_raw.sum() / base.ctl_raw.sum(), "exp_counted_vs_raw": t.exp_raw.sum() / base.exp_raw.sum()}
            for lib in ("ctl", "exp"):
                pr = base[lib + "_raw"] / base[lib + "_raw"].sum()
                pv = t[lib + "_raw"] / t[lib + "_raw"].sum()
                row[lib + "_tv_distance"] = float(0.5 * (pr - pv).abs().sum())
                ok = (base[lib + "_raw"] >= 50) & (t[lib + "_raw"] >= 1)
                lfc = np.log2(pv[ok] / pr[ok]).abs()
                row[lib + "_median_abs_log2fc"] = float(lfc.median())
                row[lib + "_p95_abs_log2fc"] = float(lfc.quantile(0.95))
            row["z_spearman_vs_raw"] = spearman(base.zscore, t.zscore)
            bh_v = set(t.index[t.is_statistically_cut.astype(bool)])
            sel_v = set(t.index[t.zscore >= autos[(v, k)]])
            row.update(n_bh_raw=len(bh_r), n_bh_variant=len(bh_v), bh_jaccard=jac(bh_r, bh_v),
                       n_selected_raw=len(sel_r), n_selected_variant=len(sel_v), selected_jaccard=jac(sel_r, sel_v))
            if k == mk:  # recovery of the published motif, at the motif's own k
                for tag, tab, bh in (("raw", base, bh_r), ("variant", t, bh_v)):
                    z = tab.zscore.to_numpy(float)
                    is_t = np.isin(tab.index.to_numpy(), list(truth))
                    n1, n0 = int(is_t.sum()), int((~is_t).sum())
                    row[f"motif_auc_{tag}"] = float((pd.Series(z).rank().to_numpy()[is_t].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))
                    row[f"motif_bh_recall_{tag}"] = len(bh & truth) / len(truth)
            rows.append(row)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fastq-dir", type=Path, default=REPO / "data/fastq")
    ap.add_argument("--jobs", type=int, default=4, help="libraries counted in parallel (BBMerge is itself multithreaded)")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    from tamipami.config import config
    selftest(args.fastq_dir)
    meta = pd.read_csv(REPO / "data/metadata/experiments.csv", encoding="utf-8-sig")
    meta = meta[~meta.cont1.isin(EXCLUDED_CONTROLS)]
    cache = OUT / "library_counts.json"
    libs = {}
    if cache.exists():
        libs = {tuple(d["key"].split("|")): d for d in json.loads(cache.read_text()) if d["variant"] in VARIANTS and "profile_bases" in d}
    tasks, seen = [], set()
    for r in meta.to_dict("records"):
        sp = config["spacer_dict"][r["Control Library"]]
        for f1, f2 in ((r["cont1"], r["cont2"]), (r["exp1"], r["exp2"])):
            if (f1, REF) not in libs and f1 not in seen:
                seen.add(f1)
                tasks.append((str(args.fastq_dir / f1), str(args.fastq_dir / f2), sp["spacer"], sp["orientation"]))
    if tasks:
        print(f"counting {len(tasks)} libraries", flush=True)
        with ProcessPoolExecutor(args.jobs) as ex:
            for res in ex.map(count_task, tasks):
                for d in res:
                    libs[tuple(d["key"].split("|"))] = d
                d = res[0]
                print(f"  {d['key'].split('|')[0]}: {d['read_pairs']:,} pairs, {d['merged_pairs']:,} merged, {d['reads_changed']:,} reads "
                      f"changed ({d['seconds']:.0f} s)", flush=True)
        cache.write_text(json.dumps(list(libs.values())))

    lib_rows = []
    for r in meta.to_dict("records"):
        enzyme = DISPLAY_NAMES.get(r["Enzyme"], r["Enzyme"])
        for role, f1 in (("control", r["cont1"]), ("experiment", r["exp1"])):
            for v in VARIANTS:
                d = libs[(f1, v)]
                lib_rows.append({"experiment": r["Experiment"], "enzyme": enzyme, "library": role, "variant": v, "file": f1,
                                 "label": (enzyme + " exp") if role == "experiment" else f"{r['Control Library']} control ({f1.split('_')[-1].split('.')[0]})",
                                 "read_pairs": d["read_pairs"], "merged_pairs": d["merged_pairs"],
                                 "merge_rate": d["merged_pairs"] / d["read_pairs"],
                                 "reads_changed": d["reads_changed"], "fraction_reads_changed": d["reads_changed"] / d["merged_pairs"],
                                 "pam_calls_changed": d["pam_calls_changed"],
                                 "fraction_pam_calls_changed": d["pam_calls_changed"] / d["merged_pairs"],
                                 **{k: d[k] for k in d if k.startswith(("spacer_", "pam3_", "pam4_", "pam5_")) and not isinstance(d[k], list)},
                                 "sites_detected": d["detections"], "sites_per_merged_pair": d["detections"] / d["merged_pairs"],
                                 "counted_pams": d["counted"]})
    lib = pd.DataFrame(lib_rows)
    ref = lib[lib.variant == REF].set_index(["experiment", "library"])
    lib["sites_vs_raw"] = [x.sites_detected / ref.loc[(x.experiment, x.library), "sites_detected"] for x in lib.itertuples()]
    lib["counted_pams_vs_raw"] = [x.counted_pams / ref.loc[(x.experiment, x.library), "counted_pams"] for x in lib.itertuples()]
    lib.to_csv(OUT / "library_stats.csv", index=False)
    prof = []
    for r in meta.to_dict("records"):
        sp = config["spacer_dict"][r["Control Library"]]
        for role, f1 in (("control", r["cont1"]), ("experiment", r["exp1"])):
            d = libs[(f1, REF)]
            for q, (n, c, b) in enumerate(zip(d["profile_n"], d["profile_corrected"], d["profile_bases"])):
                tot = sum(b)
                bits = -sum(x / tot * np.log2(x / tot) for x in b if x) if tot else np.nan
                prof.append({"diversity_bits": bits, "kind": "random" if bits > 1.0 else "fixed","enzyme": DISPLAY_NAMES.get(r["Enzyme"], r["Enzyme"]), "library": role, "file": f1, "orientation": sp["orientation"],
                             "spacer_length": len(sp["spacer"]), "position_from_spacer_start": q - 15, "n": n, "corrected": c,
                             "fraction_corrected": c / n if n else np.nan})
    pd.DataFrame(prof).to_csv(OUT / "correction_profile.csv", index=False)

    rows = []
    for r in meta.to_dict("records"):
        rows += compare(r, libs, config["spacer_dict"][r["Control Library"]]["orientation"])
    cmp_ = pd.DataFrame(rows)
    cmp_.to_csv(OUT / "merge_comparison.csv", index=False)
    prof = pd.read_csv(OUT / "correction_profile.csv")
    write_summary(lib, cmp_, prof)
    try:
        per_position_plot(prof, OUT / "merging.png")
    except ImportError:
        pass


def error_table(lib):
    """One row per enzyme and library: how often BBMerge changed a base, and where."""
    d = lib[lib.variant == REF].copy()
    d["any_corrected"] = d.reads_changed / d.merged_pairs
    d["spacer_corrected_frac"] = d.spacer_corrected / d.spacer_n
    for k in KS:
        d[f"pam{k}_corrected_frac"] = d[f"pam{k}_corrected"] / d[f"pam{k}_n"]
    d["spacer_found_only_after_correction"] = d.spacer_corrected_only / d.merged_pairs
    d["spacer_lost_after_correction"] = d.spacer_raw_only / d.merged_pairs
    return d


def write_summary(lib, cmp_, prof):
    d = error_table(lib)
    L = ["# Error correction by BBMerge (generated by run_merging_benchmark.py)\n",
         "Only read pairs that BBMerge merged are analyzed. Raw R1 is the original forward read; corrected R1 is the merged read cut "
         "to the R1 length. A base counts as corrected where the two differ. The spacer is the guide/target sequence the counter "
         "searches for (the detection barcode); the PAM windows are the 3, 4 and 5 bases next to it that TAMIPAMI counts "
         "(the nearest k bases, as in the 3- and 4-mer tables). Spacer and PAM fractions use the reads in which the spacer is found "
         "in the corrected read (and, for the PAM, the whole window lies inside the read).\n",
         "## Per-base correction rate at constant and variable positions\n",
         "Positions are those from 15 bases before the spacer to 15 bases after it (see correction_profile.csv and merging.png). "
         "A position is random when the corrected reads show more than 1 bit of base diversity there, otherwise fixed.\n",
         "| Enzyme | library | file | fixed positions | median % corrected (fixed) | random positions | median % corrected (random) | random positions (from spacer start) |",
         "|---|---|---|---|---|---|---|---|"]
    for r in position_summary(prof).itertuples():
        L.append(f"| {r.enzyme} | {r.library} | {r.file} | {r.fixed_positions} | {r.fixed_median_pct:.3f} | {r.random_positions} | "
                 f"{r.random_median_pct:.2f} | {r.random_list} |")
    L += ["\n## Spacer detection with and without correction (fraction of merged pairs)\n",
          "| Enzyme | library | spacer found in raw and corrected | found only after correction | found only in raw | PAM calls changed |",
          "|---|---|---|---|---|---|"]
    for r in d.itertuples():
        L.append(f"| {r.enzyme} | {r.library} | {r.spacer_both / r.merged_pairs:.2%} | {r.spacer_found_only_after_correction:.2%} | "
                 f"{r.spacer_lost_after_correction:.2%} | {r.fraction_pam_calls_changed:.2%} |")
    L += ["\n## Effect on TAMIPAMI results, experimental library, versus raw R1 (reference table)\n",
          "These compare the analyses of the same reads. A high agreement means correction changes little; it does not say which is "
          "more correct. TV = total-variation distance of the PAM composition; |log2 FC| = absolute log2 fold change of k-mer "
          "proportions (k-mers with at least 50 raw counts); BH and selected = counts of significant and auto-selected k-mers.\n",
          "| Enzyme | k | variant | counted PAMs vs raw | TV | median abs log2 FC | z rho | BH raw / variant | BH Jaccard | selected raw / variant | selected Jaccard |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in cmp_.itertuples():
        L.append(f"| {r.enzyme} | {r.k} | {r.variant} | {r.exp_counted_vs_raw:.4f} | {r.exp_tv_distance:.4f} | {r.exp_median_abs_log2fc:.3f} | "
                 f"{r.z_spearman_vs_raw:.3f} | {r.n_bh_raw} / {r.n_bh_variant} | {r.bh_jaccard:.2f} | "
                 f"{r.n_selected_raw} / {r.n_selected_variant} | {r.selected_jaccard:.2f} |")
    (OUT / "SUMMARY.md").write_text("\n".join(L) + "\n")


def per_position_plot(prof, path):
    """Small multiples: for each distinct library, the % of reads with a base corrected by BBMerge at each position around the spacer
    (in the searched, reverse-complemented frame; PAM before the spacer for 5prime libraries, after it for 3prime ones)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    p = prof.drop_duplicates(["file", "position_from_spacer_start"]).copy()
    p["label"] = np.where(p.library == "experiment", p.enzyme + " (experiment)", p.file.str.replace(".fastq.gz", "", regex=False) + " (control)")
    files = list(dict.fromkeys(p.sort_values(["library", "enzyme"]).file))
    ncol = 3
    nrow = int(np.ceil(len(files) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(5.2 * ncol, 2.9 * nrow), sharey=True, squeeze=False)
    for a, f in zip(axes.ravel(), files):
        g = p[p.file == f].sort_values("position_from_spacer_start")
        sl, ori = int(g.spacer_length.iloc[0]), g.orientation.iloc[0]
        a.axvspan(0, sl, color="#e3e3e3", lw=0)
        pam = (-4, 0) if ori == "5prime" else (sl, sl + 4)
        a.axvspan(*pam, color="#f6c9a6", lw=0)
        for kind, col in (("fixed", "#1b6ca8"), ("random", "#c0392b")):
            h = g[g.kind == kind]  # no bar where nothing was corrected
            a.vlines(h.position_from_spacer_start, 0.001, 100 * h.fraction_corrected.where(h.fraction_corrected > 0), color=col, lw=2,
                     label=f"{kind} position" if a is axes[0, 0] else None)
        a.set_yscale("log")
        a.set_ylim(0.002, 10)
        a.set_title(g.label.iloc[0], fontsize=9)
    axes[0, 0].legend(fontsize=7, loc="upper left", title="base diversity in the reads", title_fontsize=7)
    for a in axes[-1]:
        a.set_xlabel("position relative to spacer start (grey = spacer, orange = 4-nt PAM/TAM)", fontsize=7)
    for a in axes[:, 0]:
        a.set_ylabel("% reads with base corrected")
    for a in axes.ravel()[len(files):]:
        a.axis("off")
    fig.tight_layout()
    fig.savefig(path, dpi=300)


def position_summary(prof):
    """Per-base correction rate at fixed versus random positions of each library. A position is random when the bases seen there carry
    more than 1 bit of diversity (2 bits = all four bases equally)."""
    rows = []
    for f, g in prof.drop_duplicates(["file", "position_from_spacer_start"]).groupby("file", sort=False):
        rnd = g.kind == "random"
        pos = g.position_from_spacer_start[rnd].tolist()
        rows.append({"file": f, "enzyme": g.enzyme.iloc[0], "library": g.library.iloc[0],
                     "fixed_positions": int((~rnd).sum()), "fixed_median_pct": 100 * g.fraction_corrected[~rnd].median(),
                     "random_positions": int(rnd.sum()), "random_median_pct": 100 * g.fraction_corrected[rnd].median() if rnd.any() else np.nan,
                     "random_list": ",".join(map(str, pos))})
    return pd.DataFrame(rows)


if __name__ == "__main__":
    main()
