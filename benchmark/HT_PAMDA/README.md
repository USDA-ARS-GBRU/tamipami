# TAMIPAMI vs HT-PAMDA

Measures how concordant TAMIPAMI's PAM ranking is with the rate constants from
HT-PAMDA (Walton et al., *Science* 2020), using Kendall's tau-b on the 256 four-nucleotide PAMs.

## Design

| | HT-PAMDA | TAMIPAMI |
|---|---|---|
| Enzymes | WT SpCas9 (`sample_01`), SpG (`sample_02`), SpRY (`sample_03`) | same |
| Score per 4-nt PAM | mean log10 rate constant *k* across the two spacers | z-score, uncut control vs. one timepoint |
| Rankings per enzyme | 1 (fit over all timepoints) | 3 (60 s, 480 s, 1920 s) |

That gives 3 HT-PAMDA rankings and 9 TAMIPAMI rankings, so **9 comparisons** (3 enzymes x 3 timepoints).
Higher *k* and higher z-score both mean more cleavage, so a positive tau means agreement.

- Reads: the demultiplexed single-end 65 nt reads in `HT-PAMDA/fastqs/example_demux_out`
  (`expRW086_control_1`, `expRW086_<enzyme>_pool_{10,11,12}_1`). The reverse reads are 10 nt and do not
  overlap, so TAMIPAMI runs in single-end mode (no `bbmerge`).
- PAM counting: orientation `3prime`, both HT-PAMDA spacers; counts from the two spacers are summed.
- HT-PAMDA rates: `data/htpamda_rates_corrected.csv`, the output of the HT-PAMDA `analysis-branch` with the
  top-N normalization fix (`PAMDA_3_rates.csv`). `data/htpamda_rates_original.csv` is the same run with the
  original code; pass it with `--rates` to compare.
- Statistic: `scipy.stats.kendalltau(variant="b")`, which corrects for tied ranks. HT-PAMDA floors
  non-positive rates, so it has ties; the tied fraction is in the summary table.

## Run

```bash
conda activate tamipamienv   # or any env with the TAMIPAMI requirements
PYTHONPATH=../.. python run_htpamda_comparison.py [--fastq-dir DIR] [--rates CSV] [--out DIR]
```

Takes about 20 s. Counts are cached in `results/counts/`; delete it to recount.

## Outputs (`results/`)

- `kendall_tau_summary.csv`: one row per comparison (tau, p-value, Spearman rho, tau against the effect size `diff`, tie fraction, read counts)
- `paired_scores.csv`: the 256 paired scores for every comparison
- `htpamda_vs_tamipami.png`: scatter of the nine comparisons

## Results (corrected HT-PAMDA rates)

| Enzyme | 60 s | 480 s | 1920 s |
|---|---|---|---|
| SpCas9 | 0.20 | 0.45 | 0.81 |
| SpG | 0.46 | 0.60 | 0.85 |
| SpRY | 0.63 | 0.86 | 0.90 |

Concordance rises with timepoint for every enzyme: at 60 s few PAMs have been depleted enough for TAMIPAMI to
rank them, while the HT-PAMDA rate uses all timepoints. SpRY, which cuts most PAMs quickly, agrees best.
With the original (uncorrected) HT-PAMDA rates, tau is 0.31/0.51/0.71 (SpCas9), 0.58/0.68/0.71 (SpG) and
0.67/0.84/0.81 (SpRY).

Caveats: the example data are small (about 150,000 reads per sample, a truncated subset of the published
run), and the timepoint-to-pool mapping (pools 10/11/12 = 60/480/1920 s) comes from the HT-PAMDA
reanalysis notes. The reads were demultiplexed with `ht_demux`; the HT-PAMDA rates were calculated by the
original inline-barcode pipeline on the same raw files.
