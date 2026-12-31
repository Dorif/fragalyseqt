"""Unit tests for model-based cross-channel pull-up / pull-down detection."""

import numpy as np
import pytest

from fragalyseqt.jbcd import jbcd
from fragalyseqt.pullup import (
    analyze_pullup,
    compute_signed_signal,
    detect_composite_peak_pre_lms,
    detect_pullup_channel_pair,
    estimate_channel_noise,
    evaluate_shape_guard,
    ricker_second_derivative,
)

FWHM_PER_SIGMA = 2.3548200450309493


def _gauss(t, center, height, fwhm=6.0):
    sigma = fwhm / FWHM_PER_SIGMA
    return height * np.exp(-0.5 * ((t - center) / sigma) ** 2)


def _make_peak(pos, height, fwhm=6.0, saturated=False, **extra):
    d = {
        "pos": float(pos),
        "height": float(height),
        "fwhm": float(fwhm),
        "saturated": bool(saturated),
    }
    d.update(extra)
    return d


def _synth_pair(
    alpha_specs,
    beta_specs,
    *,
    length=2000,
    noise_sd=1.5,
    baseline_drift=0.0,
    seed=42,
):
    """Build synthetic Track A signals and peak lists for a 2-channel pair."""
    rng = np.random.default_rng(seed)
    t = np.arange(length, dtype=np.float64)
    a_sig = rng.normal(0.0, noise_sd, size=length)
    b_sig = rng.normal(0.0, noise_sd, size=length)
    if baseline_drift != 0.0:
        a_sig += baseline_drift * np.sin(2.0 * np.pi * t / (length * 2.0))
        b_sig += baseline_drift * np.cos(2.0 * np.pi * t / (length * 2.0))

    a_peaks = []
    for spec in alpha_specs:
        pos, h, fwhm = spec[0], spec[1], spec[2]
        sat = spec[3] if len(spec) > 3 else False
        clip = spec[4] if len(spec) > 4 else None
        g = _gauss(t, pos, h, fwhm)
        if clip is not None:
            g = np.minimum(g, clip)
        a_sig += g
        a_peaks.append(_make_peak(pos, h, fwhm=fwhm, saturated=sat))

    b_peaks = []
    for spec in beta_specs:
        pos, h, fwhm = spec[0], spec[1], spec[2]
        add_to_list = spec[3] if len(spec) > 3 else True
        g = _gauss(t, pos, h, fwhm)
        b_sig += g
        if add_to_list:
            b_peaks.append(_make_peak(pos, h, fwhm=fwhm))

    return t, a_sig, b_sig, a_peaks, b_peaks


# ---------------------------------------------------------------------------
# Track A: noise estimation & sign-preserving baseline correction
# ---------------------------------------------------------------------------


def test_estimate_channel_noise_rejects_end_spike():
    rng = np.random.default_rng(123)
    raw = 50.0 + rng.normal(0.0, 2.0, size=2000)
    # Inject a huge dye-drop/current spike in the very last 20 samples.
    raw[-20:] += 5000.0
    dc, noise = estimate_channel_noise(raw)
    assert abs(dc - 50.0) < 2.0
    assert 4.0 < noise < 25.0


def test_track_a_preserves_negative_pulldown_unlike_jbcd():
    t = np.arange(1200, dtype=np.float64)
    # Slow baseline + a positive allele peak + a negative pull-down dip (-300).
    baseline = 100.0 + 25.0 * np.sin(t / 300.0)
    raw = baseline + _gauss(t, 400.0, 2000.0, 6.0) - _gauss(t, 700.0, 300.0, 6.0)

    # jBCD truncates negatives completely.
    _, jb = jbcd(raw, half_window=15)
    assert np.min(jb["signal"]) >= -1e-9
    assert jb["signal"][700] >= 0.0

    # Track A preserves the negative pull-down trough near -300.
    signed = compute_signed_signal(raw, baseline_window=101)
    assert signed[700] < -220.0
    assert signed[400] > 1900.0


# ---------------------------------------------------------------------------
# Stage 1: Goor et al. (2021) core algorithm (Steps A–H)
# ---------------------------------------------------------------------------


def test_linear_pullup_recovery_and_partial_correction():
    """Pure linear 5% pull-up + one coinciding real allele (partial pull-up)."""
    theta_true = 0.05
    a_specs = [
        (200, 4000, 6.0),
        (350, 6000, 6.0),
        (500, 8000, 6.0),
        (650, 10000, 6.0),
        (800, 12000, 6.0),
        (950, 7000, 6.0),  # coinciding real allele in beta (+1500 RFU)
    ]
    b_specs = [
        (200, theta_true * 4000, 6.0, True),
        (350, theta_true * 6000, 6.0, True),
        (500, theta_true * 8000, 6.0, True),
        (650, theta_true * 10000, 6.0, True),
        (800, theta_true * 12000, 6.0, True),
        (950, theta_true * 7000 + 1500.0, 6.0, True),
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=1
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    model = res["models"][(1, 2, "in_scale")]
    assert model["theta1"] == pytest.approx(theta_true, abs=0.005)
    assert abs(model["theta2"]) < 1e-6

    verdicts = res["peaks"][2]
    for i in range(5):
        assert verdicts[i]["status"] == "pure"
        assert verdicts[i]["corrected_height"] == 0.0
    assert verdicts[5]["status"] == "partial"
    assert verdicts[5]["corrected_height"] == pytest.approx(1500.0, rel=0.05)


def test_quadratic_pullup_recovery():
    """Nonlinear CCD response y = theta1 * x + theta2 * x^2."""
    th1, th2 = 0.02, 4e-6
    heights = [2000, 4000, 6000, 8000, 10000, 14000]
    a_specs = [(200 + i * 140, h, 6.0) for i, h in enumerate(heights)]
    b_specs = [
        (200 + i * 140, th1 * h + th2 * (h ** 2), 6.0, True)
        for i, h in enumerate(heights)
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=0.8, seed=2
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=50.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    # Verify fitted curve predicts true pull-up within 3% across the range.
    for h in heights:
        pred = m["theta1"] * h + m["theta2"] * (h ** 2)
        truth = th1 * h + th2 * (h ** 2)
        assert pred == pytest.approx(truth, rel=0.03)
    assert all(v["status"] == "pure" for v in res["peaks"][2])


def test_negative_pulldown_restores_underestimated_allele_height():
    """Negative pull-down (-4%) creates dips in raw beta and depresses a real allele."""
    theta_true = -0.04
    a_specs = [
        (200, 5000, 6.0),
        (350, 7000, 6.0),
        (500, 9000, 6.0),
        (650, 11000, 6.0),
        (800, 10000, 6.0),  # coincides with real allele of true height 1000 -> measured 600
    ]
    # First 4 peaks produce negative dips (not in positive find_peaks -> category (b)),
    # 5th peak depresses a real 1000-RFU allele down to 600 RFU (detected positive peak).
    b_specs = [
        (200, theta_true * 5000, 6.0, False),
        (350, theta_true * 7000, 6.0, False),
        (500, theta_true * 9000, 6.0, False),
        (650, theta_true * 11000, 6.0, False),
        (800, 1000.0 + theta_true * 10000, 6.0, True),
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=3
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    assert m["theta1"] < -0.025
    v = res["peaks"][2][0]
    assert v["status"] == "partial"
    assert v["pullup_delta"] < -250.0
    assert v["corrected_height"] > v["raw_height"]
    assert v["corrected_height"] == pytest.approx(1000.0, rel=0.08)


def test_goor_fig3_scenario_no_false_pullup():
    """Reproduce Fig. 3 (Goor et al., p. 10): 2 coinciding peaks + 3 taller cat-(d) peaks."""
    a_specs = [
        (200, 3000, 6.0),
        (350, 3200, 6.0),
        (500, 8000, 6.0),
        (650, 9000, 6.0),
        (800, 10000, 6.0),
    ]
    # Only the two smaller alpha peaks happen to have peaks in beta; the 3 tallest do not.
    b_specs = [
        (200, 240.0, 6.0, True),
        (350, 260.0, 6.0, True),
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=4
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    assert abs(m["theta1"]) < 1e-6
    assert abs(m["theta2"]) < 1e-6
    for v in res["peaks"][2]:
        assert v["status"] == "none"
        assert v["corrected_height"] == pytest.approx(v["raw_height"])


def test_category_c_masked_peak_excluded_from_regression():
    """Tall nearby peak in beta whose tail overlaps alpha center is masked (cat c)."""
    theta_true = 0.05
    a_specs = [
        (200, 4000, 6.0),
        (350, 6000, 6.0),
        (500, 8000, 6.0),
        (650, 10000, 6.0),
        (800, 5000, 6.0),  # masked by huge neighbour at 807 in beta
    ]
    b_specs = [
        (200, theta_true * 4000, 6.0, True),
        (350, theta_true * 6000, 6.0, True),
        (500, theta_true * 8000, 6.0, True),
        (650, theta_true * 10000, 6.0, True),
        (807, 15000.0, 6.0, True),  # tail at 800 is >> noise_beta, center outside +-3 dp
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=5
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    assert m["theta1"] == pytest.approx(theta_true, abs=0.005)
    # The neighbouring 15000 RFU allele is untouched.
    assert res["peaks"][2][4]["status"] == "none"


def test_cumulative_pullup_from_two_channels_below_rfu():
    """Step H: two channels both leak into ch 3, dropping a partial peak below threshold."""
    rng = np.random.default_rng(6)
    length = 2200
    t = np.arange(length, dtype=np.float64)
    c1 = rng.normal(0.0, 1.0, size=length)
    c2 = rng.normal(0.0, 1.0, size=length)
    c3 = rng.normal(0.0, 1.0, size=length)

    p1, p2, p3 = [], [], []
    # Channel 1 -> Channel 3: 5% pull-up at 4 separate positions + shared pos 1000.
    for pos, h in [(200, 4000), (350, 6000), (500, 8000), (650, 10000)]:
        c1 += _gauss(t, pos, h)
        c3 += _gauss(t, pos, 0.05 * h)
        p1.append(_make_peak(pos, h))
        p3.append(_make_peak(pos, 0.05 * h))

    # Channel 2 -> Channel 3: 5% pull-up at 4 separate positions.
    for pos, h in [(1200, 4000), (1350, 6000), (1500, 8000), (1650, 10000)]:
        c2 += _gauss(t, pos, h)
        c3 += _gauss(t, pos, 0.05 * h)
        p2.append(_make_peak(pos, h))
        p3.append(_make_peak(pos, 0.05 * h))

    # Shared position 1000: ch1=6000 (delta=300), ch2=6000 (delta=300),
    # true minor signal = 60 RFU -> measured 660 RFU.
    # Each single pair sees 660 vs expected 300 -> partial,
    # but cumulative correction 660 - 600 = 60 < 100 -> partial_below_rfu.
    c1 += _gauss(t, 1000, 6000)
    c2 += _gauss(t, 1000, 6000)
    c3 += _gauss(t, 1000, 660)
    p1.append(_make_peak(1000, 6000))
    p2.append(_make_peak(1000, 6000))
    p3.append(_make_peak(1000, 660))

    res = analyze_pullup(
        channels={1: c1, 2: c2, 3: c3},
        peaks_by_channel={1: p1, 2: p2, 3: p3},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    shared_verdict = res["peaks"][3][-1]
    assert shared_verdict["status"] == "partial_below_rfu"
    assert shared_verdict["corrected_height"] == 0.0
    assert len(shared_verdict["sources"]) == 2
    assert shared_verdict["pullup_delta"] == pytest.approx(600.0, rel=0.06)


def test_edge_cases_small_n_uncertain_zero_W_and_linear_fallback():
    """n < 4 yields uncertain; W == 0 does not divide by zero; identical x falls back to linear."""
    # Case 1: only 2 peaks total (< 4) -> uncertain pull-up.
    a_specs = [(200, 5000, 6.0), (400, 7000, 6.0)]
    b_specs = [(200, 250.0, 6.0, True), (400, 350.0, 6.0, True)]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=7
    )
    res_small = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
    )
    assert all(v["status"] == "uncertain" for v in res_small["peaks"][2])

    # Case 2: identical alpha heights (degenerate quadratic design matrix) + exact ratios (W == 0).
    a_specs2 = [(200 + i * 150, 5000, 6.0) for i in range(5)]
    b_specs2 = [(200 + i * 150, 250.0, 6.0, True) for i in range(5)]
    _, a_sig2, b_sig2, a_peaks2, b_peaks2 = _synth_pair(
        a_specs2, b_specs2, noise_sd=0.0, seed=8
    )
    res_deg = analyze_pullup(
        channels={1: a_sig2, 2: b_sig2},
        peaks_by_channel={1: a_peaks2, 2: b_peaks2},
        analytical_thresholds=100.0,
    )
    m = res_deg["models"][(1, 2, "in_scale")]
    assert m["theta1"] == pytest.approx(0.05, abs=1e-4)
    assert m["theta2"] == 0.0
    assert all(v["status"] == "pure" for v in res_deg["peaks"][2])


def test_ils_channel_is_source_but_never_suppressed():
    """ILS peaks act as alpha sources into sample dyes, but ILS itself is never suppressed."""
    a_specs = [(200 + i * 150, 4000 + i * 1000, 6.0) for i in range(5)]
    b_specs = [(200 + i * 150, 0.05 * (4000 + i * 1000), 6.0, True) for i in range(5)]
    _, ils_sig, dye_sig, ils_peaks, dye_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=9
    )
    res = analyze_pullup(
        channels={5: ils_sig, 4: dye_sig},
        peaks_by_channel={5: ils_peaks, 4: dye_peaks},
        ils_channels={5},
        analytical_thresholds=100.0,
    )
    # Channel 4 peaks caused by ILS channel 5 are detected as pure pull-up.
    assert all(v["status"] == "pure" for v in res["peaks"][4])
    # ILS channel 5 peaks remain untouched.
    assert all(v["status"] == "none" for v in res["peaks"][5])


# ---------------------------------------------------------------------------
# Stage 2: Two-stage LoG / Ricker ("Mexican hat") morphological guard
# ---------------------------------------------------------------------------


def test_ricker_second_derivative_peak_sign_and_symmetry():
    """Positive Gaussian -> positive LoG peak at apex; negative dip -> negative LoG trough."""
    t = np.arange(100, dtype=np.float64)
    pos_g = _gauss(t, 50.0, 1000.0, fwhm=6.0)
    neg_g = -pos_g
    r_pos = ricker_second_derivative(pos_g, sigma=2.0)
    r_neg = ricker_second_derivative(neg_g, sigma=2.0)
    assert int(np.argmax(r_pos)) == 50
    assert r_pos[50] > 0.0
    assert int(np.argmin(r_neg)) == 50
    assert r_neg[50] < 0.0
    assert np.allclose(r_pos, -r_neg, atol=1e-10)


def test_hook1_pre_lms_excludes_composite_peak_on_small_sample():
    """Hook 1 (pre-LMS): on n=5 with a composite shoulder peak, slope stays accurate;
    and on clean n=4 pairs, Hook 1 does not degrade sample size below 4."""
    theta_true = 0.05
    t = np.arange(2000, dtype=np.float64)
    rng = np.random.default_rng(10)
    a_sig = rng.normal(0.0, 1.0, size=2000)
    b_sig = rng.normal(0.0, 1.0, size=2000)

    clean_pairs = [(200, 4000), (400, 6000), (600, 8000), (800, 10000)]
    a_peaks = []
    b_peaks = []
    for pos, h in clean_pairs:
        a_sig += _gauss(t, pos, h, 6.0)
        b_sig += _gauss(t, pos, theta_true * h, 6.0)
        a_peaks.append(_make_peak(pos, h, 6.0))
        b_peaks.append(_make_peak(pos, theta_true * h, 6.0))

    # 5th peak at 1100: pull-up (450 RFU) + minor allele shifted by +5.2 dp (420 RFU)
    # -> distinct hidden shoulder in LoG at sigma_1 while peak height (~500) is near pull-up.
    a_sig += _gauss(t, 1100.0, 9000.0, 6.0)
    comp_wave = _gauss(t, 1100.0, 450.0, 6.0) + _gauss(t, 1105.2, 420.0, 6.0)
    b_sig += comp_wave
    a_peaks.append(_make_peak(1100.0, 9000.0, 6.0))
    b_peaks.append(_make_peak(1100.3, float(np.max(comp_wave)), 8.2))

    # Verify Hook 1 flags the composite peak directly.
    is_comp, reason = detect_composite_peak_pre_lms(
        b_sig, a_peaks[-1], b_peaks[-1], noise_beta=6.0
    )
    assert is_comp is True
    assert reason == "pre_lms_composite"

    # Full run: slope stays near 0.05, clean 4 peaks are pure, 5th peak is protected.
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    assert m["theta1"] == pytest.approx(theta_true, abs=0.006)
    for i in range(4):
        assert res["peaks"][2][i]["status"] == "pure"
    assert res["peaks"][2][4]["status"] in ("partial", "uncertain")
    assert res["peaks"][2][4]["shape_flag"] is True


def test_hook2_rescues_shifted_minor_allele_with_pullup_matching_height():
    """Hook 2 (post-LMS): minor allele with height matching expected pull-up,
    shifted by +2.0 dp inside +-w_alpha/2, is downgraded from pure to partial/uncertain."""
    theta_true = 0.05
    a_specs = [
        (200, 4000, 6.0),
        (350, 6000, 6.0),
        (500, 8000, 6.0),
        (650, 10000, 6.0),
        (800, 12000, 6.0),
        (950, 8000, 6.0),  # expected pull-up = 400 RFU
    ]
    # At 950, instead of centered pull-up, place a minor allele at 952.0 (within +-3 dp)
    # whose height is 405 RFU — identical to the predicted pull-up height!
    b_specs = [
        (200, theta_true * 4000, 6.0, True),
        (350, theta_true * 6000, 6.0, True),
        (500, theta_true * 8000, 6.0, True),
        (650, theta_true * 10000, 6.0, True),
        (800, theta_true * 12000, 6.0, True),
        (952.0, 405.0, 6.0, True),
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=11
    )

    # Without shape guard, height-only LMS falsely calls peak 5 a pure pull-up.
    res_no_guard = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=False,
    )
    assert res_no_guard["peaks"][2][5]["status"] == "pure"

    # With shape guard enabled, Hook 2 rescues the shifted minor allele!
    res_guard = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    v5 = res_guard["peaks"][2][5]
    assert v5["status"] in ("partial", "uncertain")
    assert v5["shape_flag"] is True
    assert v5["corrected_height"] > 100.0


def test_hidden_shoulder_unimodal_in_signal_detected_by_ricker():
    """Unimodal sum of two close Gaussians (not split by find_peaks) triggers LoG criterion 3a."""
    from scipy.signal import find_peaks

    t = np.arange(400, dtype=np.float64)
    # Primary peak at 200 (FWHM=6 -> sigma=2.548).
    a_sig = _gauss(t, 200.0, 8000.0, 6.0)
    # Pull-up (300 at 200) + close minor allele (190 at 204.2):
    # separation 4.2 dp < 2*sigma (5.1 dp) -> signal stays strictly unimodal!
    b_sig = _gauss(t, 200.0, 300.0, 6.0) + _gauss(t, 204.2, 190.0, 6.0)
    pk_idx, _ = find_peaks(b_sig, height=50.0)
    assert len(pk_idx) == 1  # confirmed unimodal in raw signal

    a_peak = _make_peak(200.0, 8000.0, 6.0)
    b_peak = _make_peak(float(pk_idx[0]), float(b_sig[pk_idx[0]]), 7.8)
    guard = evaluate_shape_guard(
        a_sig, b_sig, a_peak, b_peak, lag_dp=0.0, noise_beta=5.0, off_scale=False
    )
    assert guard["veto"] is True
    assert guard["reason"] in (
        "log_ricker_shoulder",
        "residual_peak",
        "curvature_fwhm_mismatch",
        "position_shift",
    )


def test_scale_space_causality_no_false_veto_on_noisy_pure_pullup():
    """True in-scale pure pull-up with realistic noise must NOT trigger Hook 1 or Hook 2."""
    theta_true = 0.06
    a_specs = [
        (200, 4000, 6.0),
        (360, 6000, 6.0),
        (520, 8000, 6.0),
        (680, 10000, 6.0),
        (840, 12000, 6.0),
        (1000, 7500, 6.0),
    ]
    # Add a small systematic lag (+0.35 dp) between alpha and beta channels.
    lag = 0.35
    b_specs = [
        (pos + lag, theta_true * h, 6.0, True) for pos, h, _ in a_specs
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=3.0, seed=12
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    for v in res["peaks"][2]:
        assert v["status"] == "pure"
        assert v["shape_flag"] is False


def test_off_scale_rabbit_ears_disables_both_morphological_hooks():
    """Saturated (off-scale) primary peaks with M-shaped 'rabbit ears' pull-up
    must disable both Hook 1 and Hook 2 and be classified by the off-scale branch."""
    t = np.arange(2000, dtype=np.float64)
    rng = np.random.default_rng(13)
    a_sig = rng.normal(0.0, 1.0, size=2000)
    b_sig = rng.normal(0.0, 1.0, size=2000)

    a_peaks = []
    b_peaks = []
    for i, h_true in enumerate([40000, 45000, 50000, 55000, 60000]):
        pos = 250.0 + i * 250.0
        # Clipped flat-top primary peak at ADC ceiling 32767.
        a_sig += np.minimum(_gauss(t, pos, h_true, 7.0), 32767.0)
        # M-shaped ("rabbit ears") off-scale pull-up in beta (two peaks +-3.5 dp).
        pu_h = 0.03 * h_true
        b_sig += _gauss(t, pos - 3.5, pu_h, 5.0) + _gauss(t, pos + 3.5, pu_h, 5.0)
        a_peaks.append(_make_peak(pos, h_true, fwhm=7.0, saturated=True))
        b_peaks.append(_make_peak(pos - 3.2, pu_h, fwhm=9.5, saturated=False))

    # Direct checks: both hooks are strictly inactive for off_scale=True.
    comp, _ = detect_composite_peak_pre_lms(
        b_sig, a_peaks[0], b_peaks[0], noise_beta=5.0, off_scale=True
    )
    assert comp is False
    guard = evaluate_shape_guard(
        a_sig, b_sig, a_peaks[0], b_peaks[0], lag_dp=0.0, noise_beta=5.0, off_scale=True
    )
    assert guard["veto"] is False

    # Full run: off_scale branch classifies the 5 rabbit-ears artifacts as pure pull-up.
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    assert (1, 2, "off_scale") in res["models"]
    for v in res["peaks"][2]:
        assert v["status"] == "pure"
        assert v["shape_flag"] is False


# ---------------------------------------------------------------------------
# Regression tests: physical caps, extrapolation safety, moderate-SNR shift
# ---------------------------------------------------------------------------


def test_ladder_like_coinciding_full_height_peaks_never_flagged_pure():
    """Coinciding full-height alleles (ratio > 0.30, e.g. allelic ladders) must
    not build a bogus ~0.95 pull-up slope or suppress real rungs as pure."""
    a_specs = [(200 + i * 140, 2000.0 + i * 50.0, 6.0) for i in range(6)]
    b_specs = [(200 + i * 140, 1900.0 + i * 40.0, 6.0, True) for i in range(6)]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=21
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    assert m["theta1"] == 0.0
    assert m["theta2"] == 0.0
    for v in res["peaks"][2]:
        assert v["status"] == "none"
        assert v["corrected_height"] == pytest.approx(v["raw_height"])


def test_high_ratio_real_allele_excluded_from_lms_but_gets_partial_correction():
    """A coinciding high-ratio real allele (y/x > 0.30) is kept out of LMS
    calibration while still receiving partial height correction from the true
    5% pull-up model established by the other peaks."""
    theta_true = 0.05
    a_specs = [
        (200, 4000, 6.0),
        (350, 6000, 6.0),
        (500, 8000, 6.0),
        (650, 10000, 6.0),
        (800, 12000, 6.0),
        (950, 4000, 6.0),  # coincides with a 3000-RFU real allele (ratio 0.75)
    ]
    b_specs = [
        (200, theta_true * 4000, 6.0, True),
        (350, theta_true * 6000, 6.0, True),
        (500, theta_true * 8000, 6.0, True),
        (650, theta_true * 10000, 6.0, True),
        (800, theta_true * 12000, 6.0, True),
        (950, theta_true * 4000 + 2800.0, 6.0, True),
    ]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=22
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    assert m["theta1"] == pytest.approx(theta_true, abs=0.005)
    for i in range(5):
        assert res["peaks"][2][i]["status"] == "pure"
    v5 = res["peaks"][2][5]
    assert v5["status"] == "partial"
    assert v5["corrected_height"] == pytest.approx(2800.0, rel=0.05)


def test_quadratic_extrapolation_capped_and_no_pulldown_sign_inversion():
    """Strong negative quadratic curvature on moderate inliers must never
    explode or invert positive pull-up into fake negative pull-down on a much
    taller peak (prevents +1M RFU Corrected Height outliers)."""
    # Concave positive pull-up inliers in [2000..6000]: y = 0.08*x - 7e-6*x^2
    # (still positive on inliers, but naive parabola would turn strongly
    # negative at x=30000: 2400 - 6300 = -3900, inflating corrected_height!).
    inlier_hs = [2000.0, 3000.0, 4000.0, 5000.0, 6000.0]
    a_specs = [(200 + i * 160, h, 6.0) for i, h in enumerate(inlier_hs)]
    b_specs = [
        (200 + i * 160, 0.08 * h - 7e-6 * (h ** 2), 6.0, True)
        for i, h in enumerate(inlier_hs)
    ]
    # Add a much taller in-scale peak at x=28000 with a coinciding 2500-RFU allele.
    a_specs.append((1200, 28000.0, 6.0))
    b_specs.append((1200, 3500.0, 6.0, True))
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, length=1800, noise_sd=0.8, seed=23
    )
    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=False,
    )
    v_tall = res["peaks"][2][-1]
    assert v_tall["pullup_delta"] >= 0.0  # no sign flip into fake pull-down
    assert v_tall["pullup_delta"] <= 0.30 * 28000.0 + 1e-6
    assert v_tall["corrected_height"] <= v_tall["raw_height"] + 1e-6


def test_in_scale_uses_track_a_signed_alpha_height_ignoring_dc_offset():
    """In-scale calibration uses Track A baseline-corrected x_a so a large DC
    baseline offset in noJBCD raw peak heights does not bias the slope."""
    theta_true = 0.05
    dc_offset = 4000.0
    a_specs = [
        (200, 3000, 6.0),
        (360, 5000, 6.0),
        (520, 7000, 6.0),
        (680, 9000, 6.0),
        (840, 11000, 6.0),
    ]
    b_specs = [(pos, theta_true * h, 6.0, True) for pos, h, _ in a_specs]
    _, a_sig, b_sig, a_peaks, b_peaks = _synth_pair(
        a_specs, b_specs, noise_sd=1.0, seed=24
    )
    # Simulate noJBCD raw signal with +4000 RFU DC offset baked into raw trace
    # and peak["height"].
    a_raw = a_sig + dc_offset
    for p in a_peaks:
        p["height"] += dc_offset

    res = analyze_pullup(
        channels={1: a_raw, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    m = res["models"][(1, 2, "in_scale")]
    assert m["theta1"] == pytest.approx(theta_true, abs=0.005)
    assert all(v["status"] == "pure" for v in res["peaks"][2])


def test_position_shift_veto_active_at_moderate_snr():
    """At moderate SNR (3 <= |y_b|/N_b < 6), sub-pixel position shift rescues a
    shifted minor allele as uncertain, while a centered pull-up stays pure."""
    t = np.arange(400, dtype=np.float64)
    a_sig = _gauss(t, 200.0, 10000.0, 6.0)
    a_peak = _make_peak(200.0, 10000.0, 6.0)

    # SNR = 140 / 35 = 4.0 (between pos_snr_threshold=3.0 and snr_threshold=6.0).
    b_shifted = _gauss(t, 202.4, 140.0, 6.0)
    b_shifted_pk = _make_peak(202.4, 140.0, 6.0)
    guard_shifted = evaluate_shape_guard(
        a_sig, b_shifted, a_peak, b_shifted_pk,
        lag_dp=0.0, noise_beta=35.0, off_scale=False,
    )
    assert guard_shifted["veto"] is True
    assert guard_shifted["reason"] == "position_shift"
    assert guard_shifted["recommended_status"] == "uncertain"

    b_centered = _gauss(t, 200.1, 140.0, 6.0)
    b_centered_pk = _make_peak(200.1, 140.0, 6.0)
    guard_centered = evaluate_shape_guard(
        a_sig, b_centered, a_peak, b_centered_pk,
        lag_dp=0.0, noise_beta=35.0, off_scale=False,
    )
    assert guard_centered["veto"] is False


def test_off_scale_widened_coincidence_window_catches_offset_lobe():
    """Saturated primary peaks use a wider +-0.75*w_a coincidence window to
    catch slightly offset off-scale pull-up lobes (e.g. 0.65*w_a from center)."""
    t = np.arange(2000, dtype=np.float64)
    rng = np.random.default_rng(25)
    a_sig = rng.normal(0.0, 1.0, size=2000)
    b_sig = rng.normal(0.0, 1.0, size=2000)

    a_peaks = []
    b_peaks = []
    for i, h_true in enumerate([40000, 45000, 50000, 55000, 60000]):
        pos = 250.0 + i * 250.0
        w = 6.0
        offset = 3.9  # 0.65 * w_a: outside +-0.5*w_a (3.0) but inside +-0.75*w_a (4.5)
        a_sig += np.minimum(_gauss(t, pos, h_true, w), 32767.0)
        pu_h = 0.04 * h_true
        b_sig += _gauss(t, pos + offset, pu_h, 5.0)
        a_peaks.append(_make_peak(pos, h_true, fwhm=w, saturated=True))
        b_peaks.append(_make_peak(pos + offset, pu_h, fwhm=5.0, saturated=False))

    res = analyze_pullup(
        channels={1: a_sig, 2: b_sig},
        peaks_by_channel={1: a_peaks, 2: b_peaks},
        analytical_thresholds=100.0,
        shape_guard=True,
    )
    assert (1, 2, "off_scale") in res["models"]
    assert all(v["status"] == "pure" for v in res["peaks"][2])
