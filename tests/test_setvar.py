import numpy as np
import pytest
from fragalyseqt.setvar import (
    southern_fit_local, southern_fit_global, _vec_southern_3pt,
    set_spl_dgr, set_lsq_ord, set_knots, chk_key_valid,
)


# ---------------------------------------------------------------------------
# southern_fit_local
# ---------------------------------------------------------------------------

def _ladder():
    """Synthetic ladder following the Southern hyperbolic model exactly:
    bp = c / (dp - m0) + L0  with c=1e6, m0=100, L0=50.
    """
    c, m0, L0 = 1e6, 100.0, 50.0
    ladder_peaks = np.array([500, 800, 1200, 1800, 2500, 3500], dtype=float)
    size_std = c / (ladder_peaks - m0) + L0
    return ladder_peaks, size_std


def test_southern_local_at_ladder_points():
    lp, ss = _ladder()
    result = southern_fit_local(lp, ss, lp)
    # The fixture ladder follows Eq. [1] exactly, so each triplet reproduces
    # its own nodes to machine precision (measured: 1.1e-13 bp).  A loose
    # tolerance here would not notice a sizing regression large enough to
    # merge adjacent allele bins, so keep it tight.
    np.testing.assert_allclose(result, ss, atol=1e-9)


def test_southern_local_interpolation():
    lp, ss = _ladder()
    # Query between first two points — result should lie between their sizes
    query = np.array([(lp[0] + lp[1]) / 2])
    result = southern_fit_local(lp, ss, query)
    assert ss[1] < result[0] < ss[0]


def test_southern_local_output_shape():
    lp, ss = _ladder()
    query = np.linspace(lp[0], lp[-1], 50)
    result = southern_fit_local(lp, ss, query)
    assert result.shape == query.shape


# ---------------------------------------------------------------------------
# southern_fit_global
# ---------------------------------------------------------------------------

def test_southern_global_at_ladder_points():
    lp, ss = _ladder()
    result = southern_fit_global(lp, ss, lp)
    # Data generated from Eq. [1], so the single global hyperbola is an exact
    # model here and the fit is machine-precise (measured: 4.0e-13 bp).
    np.testing.assert_allclose(result, ss, atol=1e-9)


def test_southern_global_output_shape():
    lp, ss = _ladder()
    query = np.linspace(lp[0], lp[-1], 100)
    result = southern_fit_global(lp, ss, query)
    assert result.shape == query.shape


# ---------------------------------------------------------------------------
# Sizing resolution for microvariants
#
# Off-ladder microvariants (17, 17.2, 17.3, 18) sit 1 bp apart, and allele
# bins are typically +/-0.5 bp wide (panelparser.assign_alleles accepts a peak
# inside [size - left_bin, size + right_bin]).  Sizing error must therefore
# stay well under 0.5 bp, otherwise 17.3 lands in the bin of 18.  These tests
# pin that property down on a realistic (non-hyperbolic) CE migration curve,
# so a regression in the Southern code cannot silently merge adjacent bins.
# ---------------------------------------------------------------------------

# Realistic capillary migration: scan number as a function of fragment size.
# Deliberately NOT of the form of Eq. [1], so the fit is genuinely approximate.
def _ce_scan_of_size(size_bp):
    size_bp = np.asarray(size_bp, dtype=float)
    return (1150.0 + 880.0 * np.log(size_bp / 35.0)
            + 0.30 * size_bp - 1.1e-4 * size_bp ** 2)


def _gs500():
    sizes = np.array([35, 50, 75, 100, 139, 150, 160, 200, 250, 300,
                      340, 350, 400, 450, 490, 500], dtype=float)
    return _ce_scan_of_size(sizes), sizes


# 17 / 17.2 / 17.3 / 18 of a tetranucleotide repeat, 1 bp apart.
_MICRO_SIZES = 210.0 + np.array([0.0, 2.0, 3.0, 4.0])
_MICRO_LABELS = ('17', '17.2', '17.3', '18')


def test_southern_local_resolves_microvariants():
    lp, ss = _gs500()
    got = southern_fit_local(lp, ss, _ce_scan_of_size(_MICRO_SIZES))
    err = np.abs(got - _MICRO_SIZES)
    # Comfortably inside a +/-0.5 bp bin: measured worst case is ~0.007 bp.
    assert err.max() < 0.05, dict(zip(_MICRO_LABELS, got))


def test_southern_local_microvariants_stay_distinct():
    """Adjacent microvariants must not collapse onto one another."""
    lp, ss = _gs500()
    got = southern_fit_local(lp, ss, _ce_scan_of_size(_MICRO_SIZES))
    gaps = np.diff(got)
    # True gaps are 2, 1, 1 bp; each must survive with room to spare.
    assert (gaps > 0.9).all(), got
    # And each estimate must round into its own 1 bp bin.
    assert np.allclose(np.round(got), np.round(_MICRO_SIZES)), got


def test_southern_local_microvariants_survive_ladder_noise():
    """Ladder peak jitter must not push a microvariant out of its bin."""
    lp, ss = _gs500()
    rng = np.random.default_rng(4242)
    worst = 0.0
    for _ in range(200):
        noisy = np.maximum.accumulate(lp + rng.normal(0.0, 0.25, lp.size))
        got = southern_fit_local(noisy, ss, _ce_scan_of_size(_MICRO_SIZES))
        worst = max(worst, np.abs(got - _MICRO_SIZES).max())
    # 0.25-scan jitter is realistic; measured worst case is ~0.16 bp.
    assert worst < 0.5, worst


def test_southern_local_averaging_beats_single_triplet():
    """The two overlapping triplets must keep being averaged.

    Their errors have opposite signs (measured correlation -0.73), so the
    mean is several times more accurate than either triplet alone.  Picking
    one triplet instead -- an easy-looking "simplification" -- makes sizing
    worse, and this test is here to catch that.
    """
    lp, ss = _gs500()
    n = lp.size
    query = np.linspace(lp[2], lp[-3], 2000)

    idx = np.searchsorted(lp, query).astype(int)
    both = (idx >= 2) & (idx < n) & (idx + 1 < n)
    ia = np.clip(idx - 2, 0, n - 3)
    ib = np.clip(idx - 1, 0, n - 3)
    est_a = _vec_southern_3pt(ss, lp, ia, query)
    est_b = _vec_southern_3pt(ss, lp, ib, query)

    # Ground truth by numerically inverting the migration curve.
    lo = np.full(query.shape, 5.0)
    hi = np.full(query.shape, 900.0)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        above = _ce_scan_of_size(mid) > query
        hi = np.where(above, mid, hi)
        lo = np.where(above, lo, mid)
    truth = 0.5 * (lo + hi)

    # Bind the assertion to what the code actually returns, not just to the
    # arithmetic: replacing the mean with a single triplet must fail here.
    got = southern_fit_local(lp, ss, query)
    np.testing.assert_allclose(got[both], ((est_a + est_b) / 2.0)[both],
                               atol=1e-9)

    err_avg = np.abs(got - truth)[both]
    err_a = np.abs(est_a - truth)[both]
    err_b = np.abs(est_b - truth)[both]

    assert err_avg.mean() < err_a.mean()
    assert err_avg.mean() < err_b.mean()
    # The disagreement between the triplets overstates the real error: it is
    # an uncertainty indicator, not the error itself.
    assert err_avg.mean() < np.abs(est_a - est_b)[both].mean()


def test_southern_local_is_continuous_across_triplet_switch():
    """No jump where the triplet window changes (it changes at a node,
    and every triplet reproduces its own nodes exactly)."""
    lp, ss = _gs500()
    query = np.linspace(lp[0], lp[-1], 60000)
    got = southern_fit_local(lp, ss, query)
    steps = np.diff(got)
    assert (steps > 0).all()                      # strictly monotonic
    assert steps.max() < 20.0 * np.median(steps)  # no discontinuity


# ---------------------------------------------------------------------------
# set_spl_dgr
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('method,expected', [
    ('cubic spline',          3),
    ('Cubic Spline',          3),
    ('linear spline',         1),
    ('5th degree spline',     5),
    ('LSQ weighted cubic',    3),
    ('spline (no keyword)',   3),
])
def test_set_spl_dgr(method, expected):
    assert set_spl_dgr(method) == expected


# ---------------------------------------------------------------------------
# set_lsq_ord
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('method,expected', [
    ('2nd order polynomial', 2),
    ('3rd order polynomial', 3),
    ('5th order polynomial', 5),
    ('something else',       5),
])
def test_set_lsq_ord(method, expected):
    assert set_lsq_ord(method) == expected


# ---------------------------------------------------------------------------
# set_knots
# ---------------------------------------------------------------------------

def test_set_knots_weighted_returns_subarray():
    arr = np.arange(20, dtype=float)
    knots = set_knots('LSQ weighted cubic', arr, spldeg=3)
    assert knots is not None
    assert len(knots) > 0
    assert knots[0] >= arr[0]
    assert knots[-1] <= arr[-1]


def test_set_knots_non_weighted_returns_none():
    arr = np.arange(20, dtype=float)
    assert set_knots('cubic spline', arr, spldeg=3) is None


# ---------------------------------------------------------------------------
# chk_key_valid
# ---------------------------------------------------------------------------

def test_chk_key_valid_present():
    assert chk_key_valid('a', {'a': 1}) is True


def test_chk_key_valid_none_value():
    assert chk_key_valid('a', {'a': None}) is False


def test_chk_key_valid_missing():
    assert chk_key_valid('x', {'a': 1}) is False
