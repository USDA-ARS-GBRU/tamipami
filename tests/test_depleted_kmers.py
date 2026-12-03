import itertools
import numpy as np
from tamipami import pam

KMERS = ["".join(p) for p in itertools.product("ACGT", repeat=5)]


def _tables(f, lam=200, seed=0):
    rng = np.random.default_rng(seed)
    ctl = rng.poisson(lam, len(KMERS))
    exp = rng.poisson(lam, len(KMERS))
    i = KMERS.index("TTTAA")
    ctl[i] = 3 * lam
    exp[i] = rng.poisson(3 * lam * f)
    return dict(zip(KMERS, map(int, ctl))), dict(zip(KMERS, map(int, exp)))


def _row(f):
    ctl, exp = _tables(f)
    t = pam.pamSeqExp(ctl=ctl, exp=exp, position="5prime").multikmerdict[5]
    return t.set_index("kmers").loc["TTTAA"]


def test_fully_depleted_kmer_outranks_partially_depleted():
    full, part = _row(0.0), _row(0.2)
    assert np.isfinite(full["zscore"]) and full["zscore"] > part["zscore"] > 4
    assert full["is_statistically_cut"] and part["is_statistically_cut"]


def test_zscore_increases_with_depletion():
    z = [_row(f)["zscore"] for f in (1.0, 0.5, 0.2, 0.05, 0.0)]
    assert all(a < b for a, b in zip(z, z[1:]))


def test_pure_noise_has_no_calls():
    ctl, exp = _tables(1.0, seed=3)
    t = pam.pamSeqExp(ctl=ctl, exp=exp, position="5prime").multikmerdict[5]
    assert not t["is_statistically_cut"].any()
