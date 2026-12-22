# -*- coding: utf-8 -*-
"""pam:  a TamiPami module for working with PAM/TAM spacer sequences"""


import logging
from typing import Dict, List, Optional, Tuple

import numpy as np
import scipy
import pandas as pd
import matplotlib.pyplot as plt
import scipy.stats
import ckmeans
import logomaker
from skbio.stats import composition
from scipy.stats import gaussian_kde

logger = logging.getLogger(__name__)

# Largest fraction of k-mers passed on as PAM/TAM sites. Even near-PAMless nucleases such
# as SpRY prefer NRN (about half of all k-mers), and smaller selections keep the
# degenerate-sequence solve fast and provably minimal.
MAX_SELECTED_FRACTION = 0.5

# Default selection rule (see `select_kmers`). A k-mer is selected when it is depleted by more
# than MIN_DEPLETION (BH q <= SELECTION_Q) and it is abundant enough to test: its expected
# experimental count under no depletion must be at least MIN_EXPECTED reads.
MIN_DEPLETION = 0.10
MIN_EXPECTED = 50
SELECTION_Q = 0.05


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    pvals = np.asarray(pvals, dtype=float)
    m = pvals.size
    if m == 0:
        return pvals
    order = np.argsort(pvals)
    bh = pvals[order] * m / np.arange(1, m + 1)
    q_ranked = np.minimum(np.minimum.accumulate(bh[::-1])[::-1], 1.0)
    q = np.empty_like(q_ranked)
    q[order] = q_ranked
    return q


def _limiting_counts(df: pd.DataFrame) -> np.ndarray:
    """
    Reads per k-mer in the smaller of the two libraries, in expectation under no depletion.

    The expected experimental count is ctl_raw * pi / (1 - pi), where pi is the experimental
    read share among the k-mers that are not depleted (z < 2), so strongly depleted k-mers do
    not bias the library ratio. The limiting count is the smaller of the control count and that
    expected experimental count: a small experimental library lowers the second, a small
    control lowers the first.
    """
    ctl = df["ctl_raw"].to_numpy(dtype=float)
    exp = df["exp_raw"].to_numpy(dtype=float)
    keep = df["zscore"].to_numpy(dtype=float) < 2.0
    if keep.sum() < 8:
        keep = np.ones(len(df), dtype=bool)
    pi = float(exp[keep].sum() / max(ctl[keep].sum() + exp[keep].sum(), 1.0))
    pi = min(max(pi, 1e-9), 1 - 1e-9)
    return np.minimum(ctl, ctl * pi / (1.0 - pi))


def coverage_summary(df: pd.DataFrame, min_expected: float = MIN_EXPECTED) -> dict:
    """Read coverage of one k-mer length: how many k-mers are deep enough to be tested."""
    limiting = _limiting_counts(df)
    ctl = df["ctl_raw"].to_numpy(dtype=float)
    n = len(df)
    return {
        "n_kmers": n,
        "n_tested": int((limiting >= min_expected).sum()),
        "fraction_tested": float((limiting >= min_expected).mean()) if n else 0.0,
        "median_limiting_reads": float(np.median(limiting)) if n else 0.0,
        "ctl_reads_per_kmer": float(ctl.sum() / n) if n else 0.0,
        "limiting_library": "experimental" if float(np.median(limiting)) < float(np.median(ctl)) else "control",
    }


def coverage_warning(
    length: int, summary: dict, min_expected: float = MIN_EXPECTED,
    strong_below: float = 0.5, caution_below: float = 0.9,
) -> Optional[str]:
    """A warning for a k-mer length with too few reads to test most k-mers, else None."""
    frac = summary["fraction_tested"]
    if frac >= caution_below:
        return None
    advice = (
        f"Use a shorter k-mer length or sequence more reads (about {min_expected:g} or more per "
        f"k-mer in the {summary['limiting_library']} library). "
    )
    head = (
        f"Length {length}: only {summary['n_tested']} of {summary['n_kmers']} k-mers "
        f"({frac:.0%}) have at least {min_expected:g} reads in the smaller library "
        f"(median {summary['median_limiting_reads']:.0f}); the rest cannot be tested and are never selected. "
    )
    if summary["n_tested"] == 0:
        return head + "Nothing can be called at this length. " + advice
    if frac < strong_below:
        return head + "Results at this length are not reliable. " + advice
    return head + advice


def selection_legend(min_depletion: float = MIN_DEPLETION, q: float = SELECTION_Q) -> str:
    """Histogram legend title naming the test `select_kmers` applies."""
    return f"Depleted > {min_depletion:.0%}, BH q <= {q:g}"


def select_kmers(
    df: pd.DataFrame,
    min_depletion: float = MIN_DEPLETION,
    min_expected: float = MIN_EXPECTED,
    q: float = SELECTION_Q,
) -> np.ndarray:
    """
    Boolean mask (row order of `df`) of the k-mers called as cut.

    Two parameters on the compositional model of `pamSeqExp._combine_single_pair`:

    * `min_expected` (detection limit): only k-mers whose expected experimental count under no
      depletion, ctl_raw * pi / (1 - pi), is at least this are tested. pi is the experimental
      read share among the k-mers that are not depleted (z < 2), so strongly depleted k-mers
      do not bias the library ratio. Below the limit a depletion cannot be told from counting noise.
    * `min_depletion` (delta): the test is H0 "depletion <= delta" instead of "no depletion",
      i.e. the z-score is shifted by -ln(1 - delta). delta = 0 is the plain significance test.

    The tested k-mers are BH-adjusted together; the call needs q <= `q` and a positive shifted z.
    """
    tested = _limiting_counts(df) >= float(min_expected)
    shift = -np.log(1.0 - float(min_depletion)) if min_depletion > 0 else 0.0
    var = df["sigma_left"].to_numpy(dtype=float) ** 2 + df["diff_se"].to_numpy(dtype=float) ** 2
    zd = (df["diff"].to_numpy(dtype=float) - df["mu_left"].to_numpy(dtype=float) - shift) / np.sqrt(var)
    qv = np.ones(len(df))
    if tested.any():
        qv[tested] = _bh_adjust(scipy.stats.norm.sf(zd[tested]))
    return tested & (qv <= q) & (zd > 0)


class pamSeqExp:
    """A class for managing and analyzing kmer count data from PAM/TAM sequencing experiments.

    This class provides methods to process kmer data from control and experimental sequencing libraries,
    calculate kmer lengths, summarize kmer data, combine control and experimental data, group and sum kmers,
    and create multilevel kmer dictionaries. It also includes functionality to find breakpoints, check noise levels,
    and generate sequence motif logos.
    """

    def __init__(
        self,
        ctl: dict[str, int] = None,
        exp: dict[str, int] = None,
        position: str = None,
        multikmerdict: Dict[int, pd.DataFrame] = None,
    ) -> None:
        """
        Initializes the pamSeqExp object with kmer count data and positional information.

        Args:
            ctl: Dictionary of kmers and their counts from the uncut control sequencing library.
            exp: Dictionary of kmers and their counts from the library cut with the endonuclease.
            position: Orientation of the PAM relative to the guide site: '3prime' or '5prime'.
            multikmerdict: Optional precomputed dict[int -> DataFrame] containing multilevel kmer data.
        """
        self.ctl = ctl
        self.exp = exp
        self.position = position

        # Do NOT build in __init__; Streamlit hot-reloader can cause timing issues.
        # Use lazy initialization instead.
        if multikmerdict is not None and not isinstance(multikmerdict, dict):
            raise TypeError("multikmerdict must be a dict[int -> pd.DataFrame].")
        self._multikmerdict: Optional[Dict[int, pd.DataFrame]] = multikmerdict

        # Optional knobs (can be set by caller)
        self.alpha0: float = getattr(self, "alpha0", 0.5)              # Jeffreys prior
        self.dirichlet_draws: int = getattr(self, "dirichlet_draws", 8000)
        # Fixed default seed so identical inputs give identical results; set to None for a random seed
        self.random_seed: Optional[int] = getattr(self, "random_seed", 0)

    # ---------- Lazy initialization helpers ----------
    def ensure_multikmerdict(self, mink: int = 3) -> Dict[int, pd.DataFrame]:
        """Build multikmerdict if it hasn't been built yet."""
        if self._multikmerdict is None:
            self._create_multilevel(mink=mink)
        return self._multikmerdict

    @property
    def multikmerdict(self) -> Dict[int, pd.DataFrame]:
        """Property that lazily builds multikmerdict on first access."""
        return self.ensure_multikmerdict()

    @multikmerdict.setter
    def multikmerdict(self, value: Dict[int, pd.DataFrame]) -> None:
        self._multikmerdict = value

    # ---------- Core utilities ----------
    def _kmer_len(self, kmers: dict[str, int]) -> int:
        """Verify the uniformity of kmer lengths in a dictionary."""
        kmerlen: Optional[int] = None
        for kmer in kmers.keys():
            if not kmerlen:
                kmerlen = len(kmer)
            else:
                if kmerlen != len(kmer):
                    raise ValueError("All kmers must have the same length.")
        else:
            if kmerlen is None:
                raise ValueError(
                    "The `kmers` dictionary is empty, unable to determine kmer length."
                )
        return kmerlen

    def _kmersummary(self, kmer_dict: dict[str, int]) -> Dict[str, List]:
        """
        Summarizes kmer data into a dictionary containing kmers, their counts,
        and the centered log ratio (CLR) of the data.
        """
        kmers = list(kmer_dict.keys())
        counts = list(kmer_dict.values())

        if sum(counts) <= 0:
            logger.error(
                "Sum of counts is zero or negative. Check Library, spacer, and orientation settings."
            )
            raise ValueError(
                "No targets were identified in your data. Please check your Library, spacer, and orientation settings."
            )

        if any(c < 0 for c in counts):
            logger.error("Counts list contains negative integers.")
            raise ValueError(
                "Counts must be a non-empty list of non-negative integers."
            )

        try:
            # Zeros are replaced by a fixed pseudo-count (alpha0 reads, the same Jeffreys-type
            # prior the sampler uses), not by skbio's default (1/D)^2 proportion, which is a
            # fraction of a read at low depth and many reads at high depth, so a k-mer with no
            # reads got an arbitrary CLR. Capped so the replacement stays valid for tiny totals.
            delta = min(float(getattr(self, "alpha0", 0.5)) / float(sum(counts)), 0.5 / len(counts))
            refmc = composition.multi_replace(counts, delta=delta)
            clr = composition.clr(refmc).tolist()
        except Exception as e:
            logger.error(f"Error in processing kmer data: {e}")
            raise ValueError(f"Error in processing kmer data: {e}")

        return {"kmers": kmers, "counts": counts, "clr": clr}

    def _combine_single_pair(
        self, exper: dict[str, List], ctl: dict[str, List]
    ) -> pd.DataFrame:
        """
        Empirical-null compositional depletion test with finite-depth uncertainty
        propagation using a **paired baseline Dirichlet** sampler + **precision-weighted
        left-fold sigma** for the empirical null.

        Inputs MUST be outputs of _kmersummary:
            { "kmers": [...], "counts": [...], "clr": [...] }

        Steps:
        1) Paired Dirichlet: sample a shared baseline b from pooled counts,
            then sample control and experimental compositions conditioned on b.
        2) CLR per posterior draw; Diff = clr(control) - clr(experimental)
        3) Empirical null: HSM(diff_mean), sigma via left-fold reflection
            with inverse-variance weights (precision-weighted)
        4) Per-component tests: z_j = (Δ̂_j - μ_L) / sqrt(σ_L^2 + SE0_j^2), where SE0_j is the
           standard error **under the null** (the experimental draw is centered on the shared
           baseline, as in a score test), not at the observed abundance. An SE taken at the
           observed abundance grows without bound as a k-mer is depleted toward zero reads
           (Hauck-Donner effect), so fully depleted k-mers scored lower than partly depleted ones.
        5) BH-FDR
        6) 95% credible intervals added (ci_lo, ci_hi); `diff_se_alt` is the SE at the
           observed abundance, used only for these intervals
        """
        # ----- Validate alignment -----
        kmers_exp = np.asarray(exper["kmers"])
        kmers_ctl = np.asarray(ctl["kmers"])
        if not np.array_equal(kmers_exp, kmers_ctl):
            raise ValueError("Experimental and control kmers do not match.")

        kmers = kmers_ctl
        x_ctl = np.asarray(ctl["counts"], dtype=float)
        x_exp = np.asarray(exper["counts"], dtype=float)
        ctl_clr = np.asarray(ctl["clr"], dtype=float)
        exp_clr = np.asarray(exper["clr"], dtype=float)
        D = kmers.size

        # ----- Paired baseline Dirichlet sampler -----
        # Shared baseline prior from pooled counts (empirical Bayes)
        alpha0 = getattr(self, "alpha0", 0.5)
        M      = getattr(self, "dirichlet_draws", 8000)
        seed   = getattr(self, "random_seed", 0)
        rng    = np.random.default_rng(seed)

        # Pooled parameters (shared library bias)
        alpha_pool = x_ctl + x_exp + alpha0

        # Observed CLR difference -> componentwise ratio r (mean shift for experimental)
        # This uses your already-computed CLRs to define the experimental mean perturbation.
        diff_obs = exp_clr - ctl_clr
        r = np.exp(diff_obs)  # element-wise; experimental mean ~ b * r (renormalized)

        # Dirichlet concentration anchored by depths (allow optional scaling)
        k_ctl = float(np.sum(x_ctl))
        k_exp = float(np.sum(x_exp))
        kappa_scale = float(getattr(self, "kappa_scale", 1.0))  # e.g., 0.8–1.0 if you want mild overdispersion
        k_ctl_eff = max(1.0, kappa_scale * k_ctl)
        k_exp_eff = max(1.0, kappa_scale * k_exp)

        # (Optional) adaptive cap to avoid huge M*D in CI
        mc_cap = int(getattr(self, "mc_work_cap", 2_000_000))  # cap of total samples M*D
        M_eff  = min(M, max(1000, mc_cap // max(D, 1)))

        # Floor for Dirichlet draws: very small concentrations can underflow to exactly 0,
        # and log(0) would turn the whole CLR vector into NaN
        p_floor = np.finfo(float).tiny

        # Paired sampling loop
        deltas = np.empty((M_eff, D), dtype=float)
        deltas_null = np.empty((M_eff, D), dtype=float)
        # Separate stream for the null draw, so the observed-effect draws (and with them
        # diff_mean and the credible intervals) are unchanged by it
        rng_null = np.random.default_rng(None if seed is None else [seed, 1])
        for m in range(M_eff):
            # 1) Shared baseline draw
            b = rng.dirichlet(alpha_pool)

            # 2) Control draw around baseline
            p_c = rng.dirichlet(k_ctl_eff * b)

            # 3) Experimental mean: baseline * ratio, renormalized; then draw
            mean_e = b * r
            mean_e = mean_e / mean_e.sum()
            p_e = rng.dirichlet(k_exp_eff * mean_e)

            # 4) CLR and paired difference
            p_c = np.maximum(p_c, p_floor)
            p_e = np.maximum(p_e, p_floor)
            log_pc = np.log(p_c); clr_c = log_pc - log_pc.mean()
            log_pe = np.log(p_e); clr_e = log_pe - log_pe.mean()
            deltas[m] = clr_c - clr_e

            # 5) Same control draw, experimental composition centered on the baseline (the
            #    null of no depletion): its spread is the SE of the test
            p_e0 = np.maximum(rng_null.dirichlet(k_exp_eff * b), p_floor)
            log_pe0 = np.log(p_e0); clr_e0 = log_pe0 - log_pe0.mean()
            deltas_null[m] = clr_c - clr_e0

        # Posterior summaries of the paired difference
        diff_mean = deltas.mean(axis=0)
        diff_se_alt = deltas.std(axis=0, ddof=1)        # SE at the observed abundance (intervals only)
        diff_se   = deltas_null.std(axis=0, ddof=1)     # SE under the null (test and sigma weights)
        ci_lo, ci_hi = np.quantile(deltas, [0.025, 0.975], axis=0)

        # ----- Empirical null: HSM on diff_mean -----
        def _half_sample_mode(x: np.ndarray) -> float:
            xs = np.sort(x)
            while xs.size > 3:
                n = xs.size
                w = int(np.ceil(n / 2))
                spans = xs[w:] - xs[:-w]
                i = int(np.argmin(spans))
                xs = xs[i : i + w]
            return float(np.median(xs))

        mu_left = _half_sample_mode(diff_mean)

        # ----- Precision-weighted left-fold sigma -----
        # Left offsets relative to mu_left; weights from posterior precision 1/se^2
        left_mask    = (diff_mean <= mu_left)
        left_offsets = diff_mean[left_mask] - mu_left
        diff_se_left = diff_se[left_mask]

        if left_offsets.size >= 5 and np.any(left_offsets != 0):
            eps   = float(getattr(self, "null_eps", 1e-12))            # stability
            w     = 1.0 / (diff_se_left**2 + eps)                      # inverse-variance weights
            qclip = float(getattr(self, "null_weight_clip_q", 0.95))   # clip extreme weights
            w_cap = np.quantile(w, qclip)
            w     = np.minimum(w, w_cap)

            # Reflect for symmetry; compute weighted SD
            reflected = np.concatenate([left_offsets, -left_offsets])
            w_sym     = np.concatenate([w, w])
            mean_w    = np.average(reflected, weights=w_sym)
            sigma_left = float(np.sqrt(np.average((reflected - mean_w)**2, weights=w_sym)))
        else:
            # Robust fallback: MAD -> sigma on diff_mean
            mad = float(np.median(np.abs(diff_mean - mu_left)))
            sigma_left = 1.4826 * mad

        sigma_left = max(sigma_left, 1e-8)

        # ----- Component-wise tests (right-tailed) -----
        var = sigma_left**2 + diff_se**2
        z   = (diff_mean - mu_left) / np.sqrt(var)
        p_z = scipy.stats.norm.sf(z)

        p = p_z

        # BH-FDR (plain significance, delta = 0; `select_kmers` adds the detection limit and delta)
        q = _bh_adjust(p)
        is_cut = (q <= 0.05) & (z > 0)

        # ----- Effect sizes (centered at empirical null) -----
        corrected       = diff_mean - mu_left
        true_survival   = np.exp(-corrected)
        raw_depletion   = (1.0 - true_survival) * 100.0

        # ----- Assemble output DataFrame with final schema names -----
        df = pd.DataFrame({
            "kmers": kmers,
            "ctl_raw": x_ctl,
            "exp_raw": x_exp,

            # Observed CLR (from _kmersummary)
            "ctl_clr": ctl_clr,
            "exp_clr": exp_clr,

            # Effect & uncertainty from paired sampler
            "diff":   diff_mean,
            "diff_se": diff_se,
            "diff_se_alt": diff_se_alt,
            "ci_lo":  ci_lo,
            "ci_hi":  ci_hi,

            # Empirical null params (scalars repeated for convenience)
            "mu_left":   mu_left,
            "sigma_left": sigma_left,

            # Testing & FDR
            "zscore": z,
            "pvalue": p,
            "p_adjust_BH": q,
            "is_statistically_cut": is_cut,

            # Effect size (% depleted), centered at empirical null
            "true_percent_depleted": np.clip(raw_depletion, 0, 100),
        })

        df["shrunk_percent_depleted"] = np.where(
            df["is_statistically_cut"], df["true_percent_depleted"], 0.0
        )

        return df.sort_values("kmers")

    # ---------- Group & sum kmers ----------


    def _group_and_sum_kmers(
        self, df: pd.DataFrame, N: int, position: str = "3prime"
    ) -> Tuple[dict[str, int], dict[str, int]]:
        """
        Groups and sums kmer counts from a DataFrame for a specified kmer length.
        Ensures output counts are integers (as required by downstream code).
        """
        required = {"kmers", "ctl_raw", "exp_raw"}
        if not required.issubset(df.columns):
            raise ValueError("DataFrame must contain 'kmers', 'ctl_raw', and 'exp_raw' columns")

        if N <= 0:
            raise ValueError("N must be a positive integer")
        if position not in ["3prime", "5prime"]:
            raise ValueError("position must be '3prime' or '5prime'")

        # Create grouping key
        df = df.copy()
        if position == "3prime":
            df["grouped_kmer"] = df["kmers"].str[:N]
        else:  # "5prime"
            df["grouped_kmer"] = df["kmers"].str[-N:]

        # Group & sum
        grouped_df = (
            df.groupby("grouped_kmer", as_index=False)
            .agg({"ctl_raw": "sum", "exp_raw": "sum"})
        )
        grouped_df = grouped_df.rename(columns={"grouped_kmer": "kmers"})

        # ---- Robust dtype handling for integer counts ----
        def _ensure_integer_counts(series: pd.Series, name: str) -> pd.Series:
            # If already integer dtype, return as-is
            if pd.api.types.is_integer_dtype(series.dtype):
                return series

            # Convert to numeric (handles object/str), raising on bad values
            series_num = pd.to_numeric(series, errors="raise")

            # Check "integer-like": all values close to nearest integer
            rounded = np.round(series_num)
            if np.allclose(series_num, rounded, rtol=0, atol=1e-8):
                # Safe to cast
                return rounded.astype(int)

            # If not integer-like, fail loudly
            raise ValueError(
                f"Column '{name}' contains non-integer values after grouping. "
                f"Got dtype={series.dtype}, example values={series_num.iloc[:5].tolist()}"
            )

        grouped_df["ctl_raw"] = _ensure_integer_counts(grouped_df["ctl_raw"], "ctl_raw")
        grouped_df["exp_raw"] = _ensure_integer_counts(grouped_df["exp_raw"], "exp_raw")

        # Return dicts
        ctl_dict = grouped_df.set_index("kmers")["ctl_raw"].to_dict()
        exp_dict = grouped_df.set_index("kmers")["exp_raw"].to_dict()
        return ctl_dict, exp_dict


    # ---------- Create multilevel dict ----------
    def _create_multilevel(self, mink: int = 3) -> None:
        """Build multikmerdict: dict[int -> DataFrame] across k-mer lengths."""
        if self.ctl is None or self.exp is None or self.position is None:
            raise ValueError("ctl, exp, and position must be provided to build multilevel data.")

        multikmerdict: Dict[int, pd.DataFrame] = {}

        # Longest k-mer level
        kl = self._kmer_len(self.ctl)
        ctlsum = self._kmersummary(self.ctl)
        expsum = self._kmersummary(self.exp)
        multikmerdict[kl] = self._combine_single_pair(exper=expsum, ctl=ctlsum)

        # Shorter levels down to mink
        while kl > mink:
            short_ctl, short_exp = self._group_and_sum_kmers(
                df=multikmerdict[kl], N=kl - 1, position=self.position
            )
            ctlsum_short = self._kmersummary(short_ctl)
            expsum_short = self._kmersummary(short_exp)
            multikmerdict[kl - 1] = self._combine_single_pair(
                exper=expsum_short, ctl=ctlsum_short
            )
            kl -= 1

        # Store in private attribute (do NOT build in __init__)
        self._multikmerdict = multikmerdict

    # ---------- Breakpoint / diagnostics / logo ----------


    def find_breakpoint(self, length: int, type: str = "zscore") -> float:
        """
        Auto-split cutoff for a given k-mer length and score type ("diff" or "zscore").

        Strategy:
        1) Clean data (finite values).
        2) Get two clusters via ckmeans (k=2).
        3) Find KDE valley between cluster means (minimum density).
        4) Guardrails: for zscore, enforce non-negative cutoff; constrain to sensible percentiles.
        5) Fallbacks: μ_left + 2σ_left or 80th percentile when bimodality is weak.

        Returns:
        float cutoff value suitable for isolating the right tail (positives).
        """
        if type not in ["zscore", "diff"]:
            raise ValueError("Parameter `type` should be 'diff' or 'zscore'")

        df = self.multikmerdict.get(int(length))
        if df is None:
            raise KeyError(f"Length {length} not found in multikmerdict.")

        x = df[type].to_numpy(dtype=float)
        x = x[np.isfinite(x)]
        if x.size == 0:
            # No data; conservative default
            return 0.0 if type == "zscore" else float(self.multikmerdict[length]["mu_left"].iloc[0])

        # If the distribution is too small or near-constant, return a robust default
        if x.size < 16 or np.allclose(np.std(x), 0.0, atol=1e-12):
            if type == "zscore":
                return 0.0
            # For diff, a sensible split is μ_left + 2σ_left (repeated scalar per row)
            mu_left = float(self.multikmerdict[length]["mu_left"].iloc[0])
            sigma_left = float(self.multikmerdict[length]["sigma_left"].iloc[0])
            return mu_left + 2.0 * sigma_left

        # --- Cluster with ckmeans (k=2) ---
        # Note: ckmeans expects 1D array; breaks returns boundary between clusters
        try:
            boundary = float(ckmeans.breaks(x, 2)[0])
        except Exception:
            # Fallback if ckmeans fails
            boundary = float(np.median(x))

        # Identify cluster masks based on boundary
        left_mask  = x <= boundary
        right_mask = x > boundary

        # Guard against degenerate clustering
        if left_mask.sum() < 4 or right_mask.sum() < 4:
            # Not reliably bimodal; use percentile-based split
            # For zscore, prefer a non-negative cutoff
            if type == "zscore":
                return max(0.0, float(np.percentile(x, 80)))
            else:
                mu_left = float(self.multikmerdict[length]["mu_left"].iloc[0])
                sigma_left = float(self.multikmerdict[length]["sigma_left"].iloc[0])
                # Slightly more conservative than 80th percentile
                return max(mu_left + 2.0 * sigma_left, float(np.percentile(x, 75)))

        m1 = float(np.mean(x[left_mask]))
        m2 = float(np.mean(x[right_mask]))

        # Ensure m1 <= m2 (swap if necessary)
        if m1 > m2:
            m1, m2 = m2, m1

        # --- KDE valley between cluster means ---
        try:
            kde = gaussian_kde(x)
            # Build grid between the two cluster means; extend slightly to be safe
            pad = 0.05 * (m2 - m1 + 1e-12)
            grid = np.linspace(m1 - pad, m2 + pad, 512)
            dens = kde(grid)
            # Find the valley (minimum density) between the peaks
            idx_min = int(np.argmin(dens))
            cutoff = float(grid[idx_min])
        except Exception:
            # Fallback to boundary when KDE fails
            cutoff = boundary

        # --- Guardrails ---
        # Constrain to sensible percentiles to avoid pathological minima
        p60, p99 = np.percentile(x, [60, 99])
        cutoff = float(np.clip(cutoff, p60, p99))

        # For zscore, enforce non-negative cutoff (we only want the right tail)
        if type == "zscore":
            cutoff = max(0.0, cutoff)

        return cutoff

    def top_fraction_cutoff(
        self, length: int, fraction: float = MAX_SELECTED_FRACTION, type: str = "zscore"
    ) -> float:
        """
        Lowest score among the top `fraction` of k-mers of a length, so that selecting
        scores >= the returned value keeps that fraction (more only if scores are tied).
        """
        if not 0 < fraction <= 1:
            raise ValueError("`fraction` must be in (0, 1]")
        x = self.multikmerdict[int(length)][type].to_numpy(dtype=float)
        x = np.sort(x[np.isfinite(x)])[::-1]
        if x.size == 0:
            return -np.inf
        return float(x[max(1, int(fraction * x.size)) - 1])

    def limit_cutoff(
        self,
        length: int,
        cutoff: float,
        max_fraction: Optional[float] = MAX_SELECTED_FRACTION,
        type: str = "zscore",
    ) -> float:
        """
        Raise `cutoff` if needed so that at most `max_fraction` of k-mers are selected.
        `max_fraction` of None or 1 leaves the cutoff unchanged.
        """
        if max_fraction is None or max_fraction >= 1:
            return cutoff
        return max(float(cutoff), self.top_fraction_cutoff(length, max_fraction, type))

    def selected_mask(
        self,
        length: int,
        cutoff: Optional[float] = None,
        max_fraction: Optional[float] = MAX_SELECTED_FRACTION,
        min_depletion: float = MIN_DEPLETION,
        min_expected: float = MIN_EXPECTED,
    ) -> np.ndarray:
        """
        Boolean array, in row order of `multikmerdict[length]`, of the selected k-mers.

        With `cutoff` None (the default selection) the selected k-mers are those called by
        `select_kmers`: tested only above the `min_expected` detection limit, depleted by more
        than `min_depletion` at BH q <= 0.05. The significance test, not a z-score threshold,
        defines the set, so a library with no such k-mer selects none. With a `cutoff`, the
        k-mers with z >= cutoff are selected. Either way, at most the top `max_fraction` of
        k-mers by z-score are kept (None or 1: no limit).
        """
        df = self.multikmerdict[int(length)]
        z = df["zscore"].to_numpy(dtype=float)
        if cutoff is not None:
            return z >= self.limit_cutoff(length, cutoff, max_fraction)
        needed = {"ctl_raw", "exp_raw", "diff", "diff_se", "mu_left", "sigma_left", "zscore"}
        if not needed.issubset(df.columns):
            raise ValueError(
                "The k-mer table lacks columns needed for the statistical selection; "
                "pass a z-score cutoff."
            )
        mask = select_kmers(df, min_depletion=min_depletion, min_expected=min_expected)
        if max_fraction is not None and max_fraction < 1:
            mask = mask & (z >= self.top_fraction_cutoff(length, max_fraction))
        return mask

    def make_logo(
        self,
        length: int,
        cutoff: Optional[float],
        score_type: str = "zscore",
        above: bool = True,
        filename: str = None,
        kmers: Optional[List[str]] = None,
    ) -> plt.Figure | None:
        """
        Generates and (optionally) saves a sequence motif logo based on kmer significance.

        If `kmers` is given, the logo is built from exactly those k-mers and `cutoff` is ignored.

        Returns:
            matplotlib.figure.Figure if successful; None only if an unexpected error occurs.
        """
        try:
            if length not in self.multikmerdict:
                raise KeyError(f"Length {length} not found in multikmerdict.")
            df = self.multikmerdict[length]

            if score_type not in df.columns:
                raise ValueError(f"score_type '{score_type}' not found in DataFrame columns.")

            # Note: keep your original semantics — above=True selects < cutoff
            if kmers is not None:
                df_filtered = df[df["kmers"].isin(list(kmers))]
            elif above:
                df_filtered = df[df[score_type] < cutoff]
            else:
                df_filtered = df[df[score_type] >= cutoff]

            # Build probability matrix and logo
            prob_df = logomaker.alignment_to_matrix(
                sequences=df_filtered["kmers"], to_type="probability", pseudocount=0
            )
            # 1-indexed integer positions
            prob_df.index = prob_df.index + 1
            info_df = logomaker.transform_matrix(
                prob_df, from_type="probability", to_type="information"
            )

            fig, (ax_prob, ax_info) = plt.subplots(
                2, 1, figsize=(max(4, 0.9 * len(prob_df) + 2), 6), sharex=True
            )
            logomaker.Logo(prob_df, ax=ax_prob, color_scheme="colorblind_safe")
            logomaker.Logo(info_df, ax=ax_info, color_scheme="colorblind_safe")

            ax_prob.set_ylabel("Proportion")
            ax_info.set_ylabel("Bits")
            ax_info.set_ylim(0, 2)
            ax_info.set_xlabel("PAM/TAM position")
            ax_info.set_xticks(list(prob_df.index))
            ax_info.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{int(v)}"))
            for ax in (ax_prob, ax_info):
                ax.spines[["top", "right"]].set_visible(False)
            fig.tight_layout()

            # Save if requested
            if filename:
                valid_extensions = (".pdf", ".svg", ".eps", ".ps", ".png", ".jpg", ".jpeg", ".tiff")
                if filename.endswith(valid_extensions):
                    fig.savefig(filename, bbox_inches="tight")
                else:
                    logger.warning(
                        "Invalid file extension. Please use one of: %s", ", ".join(valid_extensions)
                    )

            # Always return the figure so the caller (Streamlit/app) can display it
            return fig

        except KeyError as e:
            logger.error("KeyError: Could not find the specified length in multikmerdict.")
            raise
        except ValueError as e:
            logger.error("ValueError: Invalid value encountered during logo generation.")
            raise
        except Exception as e:
            logger.error(
                "Unexpected error occurred during sequence motif graphic generation."
            )
            raise