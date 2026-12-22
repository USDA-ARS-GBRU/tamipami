"""The default selection tests depletion beyond a threshold above a detection limit, not a z-score threshold."""
import itertools

import numpy as np
import pandas as pd
import pytest
import scipy.stats

from tamipami import candidates, cli, pam, tpio

KMERS = ["".join(p) for p in itertools.product("ACGT", repeat=3)]
FLAGGED = ["AGG", "CGG", "GGG", "TGG"]  # NGG


def _table(flagged=FLAGGED, decoy="AAA", depletion=0.8):
    """64 3-mers with 1000 reads each in both libraries. The flagged ones are depleted by `depletion`;
    `decoy` is strongly depleted too but has only 5 control reads, below the detection limit."""
    rng = np.random.default_rng(1)
    n = len(KMERS)
    diff = rng.normal(0.0, 0.03, size=n)
    df = pd.DataFrame({
        "kmers": KMERS, "ctl_raw": 1000, "exp_raw": 1000,
        "mu_left": 0.0, "sigma_left": 0.05, "diff_se": 0.03,
    })
    flag = df.kmers.isin(flagged).to_numpy()
    diff[flag] = -np.log(1.0 - depletion)
    df["diff"] = diff
    if decoy:
        df.loc[df.kmers == decoy, ["ctl_raw", "diff"]] = [5, 3.0]
    df["zscore"] = (df["diff"] - df["mu_left"]) / np.sqrt(df["sigma_left"] ** 2 + df["diff_se"] ** 2)
    df["is_statistically_cut"] = df["zscore"] > 3.0
    return df


def _run_predict(tmp_path, df, *extra):
    h5 = tmp_path / "in.h5"
    tpio.export_hdf({3: df}, to_buffer=False, filename=str(h5))
    out = tmp_path / "out"
    cli.predict(cli.myparser().parse_args(["predict", "--input", str(h5), "--predict_out", str(out), *extra]))
    return out / "3"


def test_selected_mask_default_is_the_tested_depleted_set():
    obj = pam.pamSeqExp(multikmerdict={3: _table()})
    mask = obj.selected_mask(3)
    assert set(obj.multikmerdict[3].kmers[mask]) == set(FLAGGED)  # not AAA: below the detection limit


def test_min_expected_controls_the_detection_limit():
    obj = pam.pamSeqExp(multikmerdict={3: _table()})
    mask = obj.selected_mask(3, min_expected=1)
    assert "AAA" in set(obj.multikmerdict[3].kmers[mask])


def test_min_depletion_drops_weakly_depleted_k_mers():
    obj = pam.pamSeqExp(multikmerdict={3: _table(depletion=0.2)})
    assert obj.selected_mask(3, min_depletion=0.5).sum() == 0
    assert set(obj.multikmerdict[3].kmers[obj.selected_mask(3, min_depletion=0.0)]) >= set(FLAGGED)


def test_selected_mask_applies_max_fraction():
    df = _table(flagged=KMERS, decoy=None)  # every k-mer depleted
    df["zscore"] = np.arange(len(df), dtype=float) + 10  # distinct scores
    obj = pam.pamSeqExp(multikmerdict={3: df})
    assert obj.selected_mask(3, min_depletion=0.1).sum() <= 32  # top 50%
    assert obj.selected_mask(3, max_fraction=1).sum() == 64


def test_selected_mask_with_a_cutoff_uses_z():
    obj = pam.pamSeqExp(multikmerdict={3: _table()})
    mask = obj.selected_mask(3, cutoff=5.0)
    assert set(obj.multikmerdict[3].kmers[mask]) == set(FLAGGED) | {"AAA"}


def test_selected_mask_needs_the_count_columns():
    df = _table().drop(columns="ctl_raw")
    with pytest.raises(ValueError):
        pam.pamSeqExp(multikmerdict={3: df}).selected_mask(3)


def test_predict_defaults_to_the_significant_k_mers(tmp_path):
    out = _run_predict(tmp_path, _table())
    degen = pd.read_csv(out / "degenerate_pam_tam.csv")
    covered = {k for c in degen["PAM/TAM site"] for k in candidates.expand_iupac(c)}
    assert covered == set(FLAGGED)
    assert degen["proven_optimal"].all()


def test_predict_selects_nothing_when_nothing_is_significant(tmp_path):
    out = _run_predict(tmp_path, _table(flagged=[], decoy=None))
    degen = pd.read_csv(out / "degenerate_pam_tam.csv")
    assert degen.empty and list(degen.columns) == ["PAM/TAM site", "proven_optimal"]
    assert (out / "data.csv").exists() and (out / "histogram.html").exists()


def test_predict_selection_auto_ignores_the_significance_flag(tmp_path):
    df = _table(flagged=[], decoy=None)  # nothing significant
    df.loc[df.kmers.isin(FLAGGED), "zscore"] = 10.0  # but clearly separated scores
    out = _run_predict(tmp_path, df, "--selection", "auto")
    assert not pd.read_csv(out / "degenerate_pam_tam.csv").empty


def test_predict_cutoff_overrides_selection(tmp_path):
    out = _run_predict(tmp_path, _table(), "--cutoff", '{"3": 40.0}')
    degen = pd.read_csv(out / "degenerate_pam_tam.csv")
    assert list(degen["PAM/TAM site"]) == ["AAA"]


def test_selection_default_is_bh():
    assert cli.myparser().parse_args(["predict", "--predict_out", "x"]).selection == "bh"


def test_selection_parameters_have_defaults_and_are_validated():
    args = cli.myparser().parse_args(["predict", "--predict_out", "x"])
    assert (args.min_depletion, args.min_expected) == (pam.MIN_DEPLETION, pam.MIN_EXPECTED)
    with pytest.raises(SystemExit):
        cli.myparser().parse_args(["predict", "--predict_out", "x", "--min_depletion", "1"])


def test_small_control_limits_the_test_not_only_the_experimental_library():
    df = _table(decoy=None)
    df.loc[df.kmers == "CCC", "ctl_raw"] = 10      # few control reads, plenty expected after the ratio
    df["exp_raw"] = 4000                            # experimental library four times deeper
    assert "CCC" not in set(df.kmers[pam.select_kmers(df)])
    assert pam.coverage_summary(df)["n_tested"] == 63


def test_coverage_warning_levels_and_guidance():
    deep = _table(decoy=None)
    assert pam.coverage_warning(3, pam.coverage_summary(deep)) is None
    thin = _table(decoy=None)
    thin["ctl_raw"] = 20
    thin["exp_raw"] = 20
    msg = pam.coverage_warning(5, pam.coverage_summary(thin))
    assert "Nothing can be called" in msg and "shorter k-mer" in msg
    half = _table(decoy=None)
    half.loc[:40, "ctl_raw"] = 20
    assert "not reliable" in pam.coverage_warning(4, pam.coverage_summary(half))


def test_small_experimental_library_is_named_as_limiting():
    df = _table(decoy=None)
    df["exp_raw"] = 30
    summary = pam.coverage_summary(df)
    assert summary["limiting_library"] == "experimental" and summary["n_tested"] == 0


def _plain_only_table():
    """TCAC-like case: TCA has plain q < 0.05 (any depletion) but is not depleted beyond 10% at q <= 0.05.

    diff 0.25 gives z = 4.3 against the null but only 2.5 after the -ln(0.9) = 0.105 shift."""
    df = _table(flagged=[], decoy=None)
    df.loc[df.kmers == "TCA", "diff"] = 0.25
    df["zscore"] = (df["diff"] - df["mu_left"]) / np.sqrt(df["sigma_left"] ** 2 + df["diff_se"] ** 2)
    df["pvalue"] = scipy.stats.norm.sf(df["zscore"])
    df["p_adjust_BH"] = pam._bh_adjust(df["pvalue"].to_numpy())
    df["is_statistically_cut"] = (df["p_adjust_BH"] <= 0.05) & (df["zscore"] > 0)
    return df


def test_plot_flag_selected_mask_and_cli_agree(tmp_path):
    df = _plain_only_table()
    row = df[df.kmers == "TCA"].iloc[0]
    assert row.p_adjust_BH < 0.05 and row.is_statistically_cut        # plain test calls it
    assert pam.select_kmers(df, min_depletion=0.0)[df.kmers == "TCA"].all()
    obj = pam.pamSeqExp(multikmerdict={3: df})
    mask = obj.selected_mask(3)                                          # default delta = 10%
    assert not mask.any()                                                # shifted q > 0.05
    # plot colors the selection, not the plain flag
    chart = tpio.histogram_plot(df, 20, selected=mask, legend_title=pam.selection_legend())
    spec = chart.to_dict()
    assert spec["encoding"]["color"]["field"] == "selected"
    assert spec["encoding"]["color"]["legend"]["title"] == "Depleted > 10%, BH q <= 0.05"
    flags = [r["selected"] for r in spec["datasets"][spec["data"]["name"]]]
    assert flags == mask.tolist()
    # CLI selects the same k-mers and writes the same flags in the histogram
    out = _run_predict(tmp_path, df)
    assert pd.read_csv(out / "degenerate_pam_tam.csv").empty
    html = (out / "histogram.html").read_text()
    assert '"selected":true' not in html.replace(" ", "")
    assert "Depleted > 10%, BH q <= 0.05" in html
    # delta = 0 selects it everywhere
    (tmp_path / "d0").mkdir()
    out0 = _run_predict(tmp_path / "d0", df, "--min_depletion", "0")
    assert list(pd.read_csv(out0 / "degenerate_pam_tam.csv")["PAM/TAM site"]) == ["TCA"]
    assert '"selected":true' in (out0 / "histogram.html").read_text().replace(" ", "")


def test_plot_without_selection_keeps_plain_flag():
    df = _plain_only_table()
    spec = tpio.histogram_plot(df, 20).to_dict()
    assert spec["encoding"]["color"]["field"] == "is_statistically_cut"
    with pytest.raises(ValueError):
        tpio.histogram_plot(df, 20, selected=[True])
