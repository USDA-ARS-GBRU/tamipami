# Changelog

## v0.5.1

A display fix; z-scores, p-values and the selection are unchanged.

### Fixed

- **Histogram colors the selection.** The k-mer histogram (web app and `predict`'s `histogram.html`) colored bars by
  `is_statistically_cut`, the plain test for any depletion (BH q <= 0.05 over all k-mers), while the default selection
  tests depletion beyond `--min_depletion` among the tested k-mers. A k-mer with a small plain q could be colored
  significant yet not selected (AmaTnpB TCAC: plain q 0.010, shifted q 0.52). Bars are now colored by the k-mers that are
  actually selected (the `select_kmers` mask, honoring `--min_depletion`, `--min_expected` and the top-50% limit; the
  z-score cutoff in cutoff mode), with the legend "Selected" / "Not selected" under a title naming the rule, e.g.
  "Depleted > 10%, BH q <= 0.05". `tpio.histogram_plot()` takes `selected` and `legend_title`; without `selected` it
  still uses `is_statistically_cut`. Selection, z-scores and p-values are unchanged. The `p_adjust_BH`,
  `is_statistically_cut` and `shrunk_percent_depleted` columns keep the plain test, and the web app's column help says so.

## v0.5.0

Changes since v0.4.1. They change results: z-scores, the default selection and the degenerate sequences
from v0.4.1 runs will not match exactly.

### Changes that affect results

- **Fully depleted k-mers.** The z-score test used a standard error computed at the
  observed experimental abundance, which grows as the expected experimental count goes
  to zero (the Hauck-Donner effect), so a k-mer that vanished from the experimental
  library scored lower than one that was only partly depleted. The test standard error
  is now computed under the null (experimental draws centered on the shared baseline);
  the observed-abundance draws are kept only for the credible interval (`diff_se_alt`).
  In the Xiang TnpB screen this recovers ISEfa4 (TTTAA z 2.7 to 98) and all 28 reference TAMs.
- **Default selection is a tested, minimum-depletion call.** `predict` and the web app select
  the k-mers that are depleted by more than `--min_depletion` (default 0.10) at a
  Benjamini-Hochberg adjusted p-value <= 0.05, testing only k-mers whose expected
  experimental count with no depletion is at least `--min_expected` (default 50). The
  expected count uses the experimental read share of the k-mers that are not depleted,
  so strongly depleted k-mers do not bias it. A library with no qualifying k-mer gets an
  empty selection (empty `degenerate_pam_tam.csv`, no logo). The detection limit removes
  false calls on low-count k-mers (Xiang no-signal runs with a 5-mer call: 12 of 36 to 1),
  and the depletion floor removes the weakly depleted calls. `--selection auto` and the web
  app's "Z-score cutoff" option restore the clustering cutoff; `--cutoff` still sets z-score
  cutoffs explicitly. The top-50% limit still applies. New `pam.select_kmers()`,
  `pamSeqExp.selected_mask()`; `make_logo()` takes `kmers`.
- **Read-depth warnings.** The detection limit now applies to the smaller library: the control count or the expected experimental count, whichever is lower, must reach `--min_expected` (previously only the expected experimental count, so a shallow control was not caught). `predict` logs a warning, and the web app shows one above the length tab, when fewer than 90% of the k-mers at a length can be tested ("not reliable" below 50%). It names the limiting library and advises a shorter k-mer length or more reads. New `pam.coverage_summary()` and `pam.coverage_warning()`.

### Changed

- **Benchmarks moved.** The benchmark code, benchmark data and the HT-PAMDA comparison now live in
  [tamipami-benchmark](https://github.com/USDA-ARS-GBRU/tamipami-benchmark), with their history. This repository keeps the
  package, tests, assets and the `sample1k_*` example FASTQs. `benchmark/`, `data/metadata/` and `data/sim_data.py` were removed.

## v0.4.0

Changes since v0.3.4. Several of them change results, so z-scores, cutoffs and
degenerate sequences from v0.3.4 runs will not match exactly.

### Changes that affect results

- **Depth-aware statistics.** The CLR model now draws Dirichlet samples to estimate
  error from sequencing depth. P-values and Benjamini–Hochberg adjusted p-values are
  calculated more accurately. The sampler uses a fixed seed by default (0), so
  identical inputs give identical results.
- **Low-depth data.** At very low depth with strong depletion, z-scores were NaN.
  They are now finite.
- **Read counting.** The total read count was off by one. 5′ PAMs truncated by the
  end of a read are now skipped instead of counted.
- **Degenerate sequences.**
  - Candidate generation now enumerates every exact degenerate pattern.
  - The three-stage CP-SAT solve uses a deterministic time budget, so the same
    selection gives the same sequences on any machine.
  - A solve that reaches its budget returns the best exact cover found. It no
    longer fails or falls back to one sequence per k-mer.
  - Selecting all k-mers of a length returns `NNN…` instead of an error.
- **Top-50% selection limit.** By default, at most the top 50% of k-mers by z-score
  can be selected; a lower cutoff is raised to that limit. Even near-PAMless nucleases
  such as SpRY prefer NRN, and smaller selections give degenerate sequences that are
  found faster and proven minimal. The automatic cutoff never selects more than the
  top 40%, so it is unaffected.

### New

- **Optimality reporting.** When the degenerate sequences are an exact cover but not
  proven to be the smallest set:
  - the web app shows a note under the sequences;
  - `tamipami predict` logs a warning and sets `proven_optimal` to `False` in
    `degenerate_pam_tam.csv` (a new column).
- **Web app.** A "Limit selection to the top 50% of k-mers" checkbox, on by default.
- **CLI.**
  - New `predict --max_fraction` option (default 0.5; use `1` to disable the limit).
  - `predict` reads from STDIN when `--input` is omitted.
  - `--cutoff` is optional; a cutoff is computed automatically for each length when
    it is omitted.
- **Python API.** New `degenerate.solve_degenerates()`, which returns the sequences and
  a `proven_optimal` flag. `seqs_to_degenerates()` is unchanged. New
  `pamSeqExp.limit_cutoff()` and `pamSeqExp.top_fraction_cutoff()`.
- **Benchmarks.** `degenerate_solver/` (now in tamipami-benchmark) compares the degenerate solver with an
  independent global-optimum oracle on 2,365 test sets, and times selections of 5–100%
  of k-mers.

### Changed

- **CLI options aligned with the web app.** `--length` takes 3–5 (default 5). Logos use
  k-mers with z-score ≥ cutoff.
- **HDF5 export overwrites the output file instead of appending to it.**
- **Logs.**
  - The CLI log file is overwritten on each run, at INFO level by default.
  - The web app logs to `TAMIPAMI_LOGFILE` (default: `tamipami_streamlit.log` in the
    system temp directory).
- **Logo files.** Logos can also be saved as SVG, EPS, PS, PNG, JPEG or TIFF.
- **Dependencies.** Minimum versions are declared in `pyproject.toml`, including
  `ortools>=9.15,<10` and `streamlit>=1.50,<2`. `numpy` is now listed explicitly.

### Fixed

- **Security.**
  - Paths containing shell metacharacters could be interpreted by `bbmerge.sh`.
    Input files are now passed through safe symlinks.
  - The spacer search used a regular expression open to catastrophic backtracking.
  - Spacer sequences are validated (A, C, G and T only).
- **Error handling.**
  - A failed BBMerge run now raises an error. Before, it silently produced empty
    counts.
  - A missing input file raises `FileNotFoundError`.
- **Web app.**
  - Uploads are written to a private temporary directory that is deleted after
    processing, instead of the package directory.
  - Plain FASTQ uploads are no longer re-compressed.
  - The HDF5 export is built once per run.
  - Figures are closed after display, which fixes a memory leak.
  - A failure in the degenerate-sequence calculation shows a warning instead of
    stopping the app.
- **`tamipami serve`** works from any working directory.

### Docker

- **Hardening.** The image runs as a non-root user. `compose.yaml` runs the container
  with a read-only root filesystem, a `tmpfs` at `/tmp`, all capabilities dropped,
  and a 4 GB memory limit. `no-new-privileges` is not set, because it stopped the
  container from starting on the production host.
- **Image.** The image is smaller (3.3 GB, down from 3.9 GB) and has a health check.
  Upload size, error detail and solver threads (4) are set via environment variables.
- **CI.** The test suite must pass before an image is published to GHCR.
- **Vulnerability fixes.** A Trivy scan of the image went from 51 actionable HIGH or
  CRITICAL findings (6 critical) to 0.
  - `pip-requirements.txt` pins `streamlit==1.67.0` and requires `pillow>=13.0.0`,
    which fixes the critical Pillow CVEs.
  - The image build applies Ubuntu security updates (`apt-get upgrade`) and upgrades
    the conda-bundled `urllib3`, `certifi`, `setuptools` and `wheel`.
  - Five findings in build-time tooling in the base image (copies of msgpack,
    setuptools and urllib3 inside pip and conda) are accepted and documented in
    `.trivyignore`. The runtime container does not run pip or conda. Re-review them when
    the base image changes.
- **Google Analytics.** The web app now loads the tag into the parent page instead of
  the sandboxed iframe that `st.components.v1.html` creates, which did not send hits.
  `compose.yaml` loads `GA_MEASUREMENT_ID` only through
  `env_file: .env`. The redundant `${GA_MEASUREMENT_ID}` entry in `environment:` is
  removed, because it overrode the `.env` value with an empty string when the variable
  was not set in the shell. Deploy by pulling the repository on the server and running
  `docker compose up -d --force-recreate`; Watchtower updates the image but does not
  re-read `compose.yaml`.
