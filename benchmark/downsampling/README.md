# Read-depth downsampling

Responds to Reviewer 1, comment 6 (detection limit). Uses the lab's own experiments (`data/metadata/experiments.csv`, FASTQ in
`data/fastq`): SpCas9 (NGG, experiment 1; experiment 2 is left out because its control, RTW554 control 2, is partly digested and not used), AsCas12a and LbCas12a (TTTV / TTN), BrCas12b and Cas12i1 (TTN) and AmaTnpB (TTCAC).
No HT-PAMDA data is involved.

## Design

- Full-depth control and experimental 5-mer counts are made once (bbmerge, as in the TAMIPAMI workflow) and cached in
  `results/counts_5mer.json`.
- Depths are target numbers of experimental reads per k-mer, the same for every enzyme: 20,000, 10,000, 5,000, 1,000, 800, 500, 300, 200, 150, 100, 75, 50, 35 and 20. Each target is turned into a thinning fraction for each experiment (target / its full-depth reads per k-mer), and targets above an experiment's own depth are skipped. Both libraries are thinned by independent binomial draws, which is equivalent to keeping each read with that probability. The unthinned run is the reference. TAMIPAMI is rerun and the k-mers chosen by the automatic cutoff
  at k = the motif length are scored.
- Metrics that need no cutoff: AUC (do motif k-mers have higher z-scores than other k-mers?) and top-n recall. Also reported: recall and
  precision of the BH-significant k-mers, and of the automatic cutoff's selection. The automatic cutoff is a two-group split, not a
  significance test, and is unstable at the depths tested, so it is not the headline metric.
- Truth is the published motif in `experiments.csv`; recall = share of motif k-mers selected, precision = share of selected k-mers
  that match the motif. Jaccard against TAMIPAMI's own full-depth selection is also reported, because some motifs
  (for example TTN) are loose descriptions of the real preference.
- Depth is reported as experimental reads and as reads per k-mer (reads / 4^k). AmaTnpB, the shallowest experiment, has
  130,279 experimental read pairs, about 127 per 5-mer.

## Run

```bash
python benchmark/downsampling/run_downsampling.py [--reps 50] [--jobs 4]
```

Counting the FASTQ takes a few minutes (each pair is merged once). The downsampling itself is fast. Seeds are fixed.
Outputs: `results/downsampling_runs.csv` (one row per run), `downsampling_summary.csv`, `SUMMARY.md`, `downsampling.png` (main figure: one panel per enzyme, AUC and BH recall against depth, with total reads on the top axis) and
`downsampling_curves.png` (supplement: ROC and precision-recall curves per enzyme, one line per depth).
