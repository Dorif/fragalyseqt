# This file is part of FragalyseQt.
#
# FragalyseQt is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version.
#
# FragalyseQt is distributed in the hope that it will be useful, but WITHOUT
# ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
# FITNESS FOR A PARTICULAR PURPOSE. See the GNU Affero General Public License
# for more details.
#
# You should have received a copy of the GNU Affero General Public License
# along with FragalyseQt. If not, see <https://www.gnu.org/licenses/>.

"""Model-based cross-channel pull-up / pull-down detection and correction.

Implements the single-sample, model-based spectral bleed-through algorithm of
Goor, Hoffman & Riley (Forensic Sci. Int. Genet. 51, 2021, 102410; NCBI OSIRIS)
extended with a two-stage Laplacian-of-Gaussian (LoG / Ricker "Mexican hat")
morphological guard to protect minor alleles in DNA mixtures.

Design invariants
-----------------
- Pure NumPy + SciPy (`scipy.ndimage`, `scipy.signal`) — Qt-independent and
  compatible with SciPy >= 1.5 (does not use deprecated/removed
  `scipy.signal.ricker` or `scipy.signal.cwt`).
- Track A preserves the sign of the electropherogram (never uses `jbcd()`'s
  non-negative baseline clipping) so negative pull-down dips are retained and
  under-estimated allele heights are restored.
- Both morphological hooks (pre-LMS composite filter and post-LMS shape veto)
  share the same LoG / Ricker second-derivative operator and are strictly
  disabled for saturated (`off_scale`) primary peaks so flat-topped / "rabbit
  ears" saturation artifacts are handled by the dedicated off-scale branch.
"""

from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence, Set, Tuple

import numpy as np
from scipy.ndimage import gaussian_filter1d, median_filter
from scipy.signal import find_peaks

# FWHM = 2 * sqrt(2 * ln(2)) * sigma for a Gaussian peak.
_FWHM_PER_SIGMA = 2.3548200450309493
_SIGMA_PER_FWHM = 1.0 / _FWHM_PER_SIGMA

# Default thresholds documented in docs/bioinformatics/PULLUP.md.
DEFAULT_MIN_PAIRS = 4
DEFAULT_SHAPE_SNR = 6.0
DEFAULT_POS_SHAPE_SNR = 3.0
DEFAULT_PRE_LMS_SHAPE_SNR = 10.0
DEFAULT_OUTLIER_Z = 2.5
DEFAULT_MAX_IN_SCALE_RATIO = 0.30
DEFAULT_MAX_OFF_SCALE_RATIO = 0.50


def compute_signed_signal(raw_signal, baseline_window: int = 201) -> np.ndarray:
    """Track A sign-preserving slow baseline drift removal.

    Unlike ``jbcd()`` (which applies morphological grey opening and clamps
    ``baseline = np.minimum(baseline, y)``), a wide running median followed by
    Gaussian smoothing is symmetric with respect to positive peaks and negative
    pull-down dips, so pull-down troughs remain negative in ``y_signed``.
    """
    sig = np.asarray(raw_signal, dtype=np.float64)
    n = len(sig)
    if n == 0:
        return np.array([], dtype=np.float64)
    if n < 15:
        return sig - float(np.median(sig))

    # Choose an odd window wide enough to span CE peaks without tracking dips,
    # yet bounded by the signal length for short synthetic traces.
    max_win = n if (n % 2 == 1) else (n - 1)
    win = min(int(baseline_window), max(15, max_win))
    if win % 2 == 0:
        win = max(15, win - 1)
    if win > max_win:
        win = max_win

    med = median_filter(sig, size=win, mode='nearest')
    smooth_sigma = max(1.0, win / 6.0)
    baseline = gaussian_filter1d(med, sigma=smooth_sigma, mode='nearest')
    return sig - baseline


def estimate_channel_noise(
    signal,
    tail_fraction: float = 0.10,
    n_segments: int = 5,
) -> Tuple[float, float]:
    """Estimate DC offset and static peak-to-trough channel noise ``N_c``.

    Follows Goor et al. (2021, p. 10) using the signal-free tail of the run,
    split into ``n_segments`` windows and aggregated by median peak-to-trough
    so a single end-of-run spike or current drop does not inflate ``N_c``.

    Returns
    -------
    tuple[float, float]
        ``(dc_offset, noise_ptp)`` where ``noise_ptp >= 0.0``.
    """
    sig = np.asarray(signal, dtype=np.float64)
    n = len(sig)
    if n < 4:
        dc = float(np.median(sig)) if n > 0 else 0.0
        return dc, 0.0

    tail_len = max(min(n, 20), int(round(n * float(tail_fraction))))
    tail_len = min(n, tail_len)
    tail = sig[n - tail_len:]

    n_seg = max(1, min(int(n_segments), tail_len // 4))
    seg_len = tail_len // n_seg
    ptps = []
    dcs = []
    for k in range(n_seg):
        lo = k * seg_len
        hi = tail_len if k == n_seg - 1 else (k + 1) * seg_len
        seg = tail[lo:hi]
        if len(seg) < 2:
            continue
        med = float(np.median(seg))
        centered = seg - med
        dcs.append(med)
        ptps.append(float(np.max(centered) - np.min(centered)))

    if not ptps:
        med = float(np.median(tail))
        return med, float(np.max(tail) - np.min(tail))

    return float(np.median(dcs)), float(np.median(ptps))


def ricker_second_derivative(signal_window, sigma: float) -> np.ndarray:
    """Apply the Laplacian-of-Gaussian / Ricker ("Mexican hat") operator.

    Computes ``R_sigma[f](t) = (f * psi_sigma)(t) = -(G_sigma * f)''(t)``,
    where ``psi_sigma(t) = -d^2/dt^2 G_sigma(t)``.

    For a positive Gaussian peak the response attains a positive maximum at the
    apex; for a negative pull-down trough it attains a negative minimum.
    """
    arr = np.asarray(signal_window, dtype=np.float64)
    if arr.size == 0:
        return np.array([], dtype=np.float64)
    s = max(float(sigma), 0.5)
    return -gaussian_filter1d(arr, sigma=s, order=2, mode='nearest')


def _peak_pos(peak: dict) -> float:
    """Extract peak position (dp) accepting either 'pos' or 'position'."""
    if "pos" in peak:
        return float(peak["pos"])
    return float(peak["position"])


def _extract_window(
    sig: np.ndarray, center: float, half_width: int
) -> Tuple[np.ndarray, np.ndarray]:
    """Return ``(grid_indices, values)`` around ``center`` with padding."""
    n = len(sig)
    c_int = int(round(center))
    lo = max(0, c_int - half_width)
    hi = min(n - 1, c_int + half_width)
    idx = np.arange(lo, hi + 1, dtype=np.float64)
    return idx, sig[lo:hi + 1]


def _count_log_extrema(
    signed_resp: np.ndarray,
    grid: np.ndarray,
    roi_lo: float,
    roi_hi: float,
    min_height: float,
    min_prominence: float,
    min_distance: int,
) -> Tuple[np.ndarray, np.ndarray]:
    """Find significant positive peaks of ``signed_resp`` inside ``[roi_lo, roi_hi]``."""
    if len(signed_resp) < 3:
        return np.array([], dtype=np.int64), np.array([], dtype=np.float64)
    roi_mask = (grid >= roi_lo) & (grid <= roi_hi)
    roi_indices = np.where(roi_mask)[0]
    if len(roi_indices) < 3:
        return np.array([], dtype=np.int64), np.array([], dtype=np.float64)

    sub = signed_resp[roi_indices]
    peaks, props = find_peaks(
        sub,
        height=max(min_height, 0.0),
        prominence=max(min_prominence, 0.0),
        distance=max(1, int(min_distance)),
    )
    if len(peaks) == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.float64)
    abs_idx = roi_indices[peaks]
    heights = props['peak_heights']
    order = np.argsort(-heights)
    return abs_idx[order], heights[order]


def detect_composite_peak_pre_lms(
    beta_sig: np.ndarray,
    alpha_peak: dict,
    beta_peak: dict,
    noise_beta: float,
    *,
    off_scale: bool = False,
    snr_threshold: float = DEFAULT_PRE_LMS_SHAPE_SNR,
    alpha_sig: Optional[np.ndarray] = None,
) -> Tuple[bool, str]:
    """Hook 1 (early, conservative, pre-LMS): flag obvious composite peaks.

    Uses the narrow-scale LoG / Ricker operator ``R_{sigma_1}[y_beta]`` on
    Track A's signed signal to identify obvious hidden shoulders / superposed
    minor alleles before 1D-LMS slope calibration.  Flagged peaks are excluded
    from the LMS training set (like masked category (c)) so 1-2 composite peaks
    cannot bias regression at small ``n = 4..7``, while remaining eligible for
    post-LMS classification and height correction.

    Strictly disabled for ``off_scale`` primary peaks.

    Returns
    -------
    tuple[bool, str]
        ``(is_composite, reason)`` where ``reason`` is ``"pre_lms_composite"``
        when flagged and ``""`` otherwise.
    """
    if off_scale or bool(alpha_peak.get("saturated", False)):
        return False, ""

    b_arr = np.asarray(beta_sig, dtype=np.float64)
    if len(b_arr) < 7:
        return False, ""

    c_a = _peak_pos(alpha_peak)
    w_a = max(float(alpha_peak.get("fwhm", 4.0)), 2.0)
    y_b = _peak_signed_height(b_arr, beta_peak)
    noise_eff = max(float(noise_beta), 1e-6)

    if abs(y_b) / noise_eff < float(snr_threshold):
        return False, ""

    sigma_a = max(w_a * _SIGMA_PER_FWHM, 0.8)
    sigma_1 = max(0.50 * sigma_a, 0.65)

    # Pad window generously so Gaussian filter boundaries stay far outside ROI.
    pad = max(int(math.ceil(3.0 * w_a)), int(math.ceil(4.5 * sigma_1)) + 4, 14)
    grid_b, win_b = _extract_window(b_arr, c_a, pad)
    if len(win_b) < 7:
        return False, ""

    sign_b = 1.0 if y_b >= 0.0 else -1.0
    resp_b = sign_b * ricker_second_derivative(win_b, sigma_1)

    roi_lo = c_a - 1.15 * w_a
    roi_hi = c_a + 1.15 * w_a

    # Estimate LoG noise floor from peak-to-trough N_beta (~4 * sigma_noise).
    sigma_n = float(noise_beta) / 4.0
    log_noise = sigma_n * _ricker_l2_norm(sigma_1)

    roi_b_vals = resp_b[(grid_b >= roi_lo) & (grid_b <= roi_hi)]
    if roi_b_vals.size == 0:
        return False, ""
    max_resp_b = float(np.max(roi_b_vals))
    if max_resp_b <= max(5.0 * log_noise, 1e-9):
        return False, ""

    min_dist = max(2, int(round(0.30 * w_a)))
    peaks_b, _ = _count_log_extrema(
        resp_b,
        grid_b,
        roi_lo,
        roi_hi,
        min_height=max(4.5 * log_noise, 0.10 * max_resp_b),
        min_prominence=max(2.5 * log_noise, 0.03 * max_resp_b),
        min_distance=min_dist,
    )
    if len(peaks_b) < 2:
        return False, ""

    # When alpha_sig is available, require the primary alpha peak itself to be
    # unimodal at sigma_1 so a non-Gaussian primary peak does not trigger on
    # its own scaled copy.
    if alpha_sig is not None:
        a_arr = np.asarray(alpha_sig, dtype=np.float64)
        grid_a, win_a = _extract_window(a_arr, c_a, pad)
        if len(win_a) >= 7:
            resp_a = ricker_second_derivative(win_a, sigma_1)
            roi_a_vals = resp_a[(grid_a >= roi_lo) & (grid_a <= roi_hi)]
            if roi_a_vals.size > 0:
                max_resp_a = float(np.max(roi_a_vals))
                peaks_a, _ = _count_log_extrema(
                    resp_a,
                    grid_a,
                    roi_lo,
                    roi_hi,
                    min_height=0.10 * max_resp_a,
                    min_prominence=0.03 * max_resp_a,
                    min_distance=min_dist,
                )
                if len(peaks_a) > 1:
                    return False, ""

    return True, "pre_lms_composite"


def _weighted_1d_lms(
    ratios: np.ndarray,
    weights: np.ndarray,
) -> Tuple[float, float]:
    """Weighted 1D Least Median of Squares (corrected Eq. 8, Goor et al. 2021).

    Expands integer weights into a deterministic sorted sample of length
    ``N_w = sum(weights)``, finds the narrowest contiguous block of
    ``k = N_w // 2 + 1`` elements ``tau[i + k - 1] - tau[i]``, and returns
    ``(theta_star, half_width)`` where ``half_width = sqrt(W_tau)``.
    """
    expanded = np.repeat(ratios.astype(np.float64), weights.astype(np.int64))
    n_w = len(expanded)
    if n_w == 0:
        return 0.0, 0.0
    if n_w == 1:
        return float(expanded[0]), 0.0

    order = np.sort(expanded)
    k = n_w // 2 + 1
    spans = order[k - 1:] - order[:n_w - k + 1]
    min_span = float(np.min(spans))
    # Break exact ties conservatively toward 0 (no pull-up).
    best_indices = np.where(np.isclose(spans, min_span, rtol=0.0, atol=1e-12))[0]
    mids = 0.5 * (order[best_indices + k - 1] + order[best_indices])
    pick = best_indices[int(np.argmin(np.abs(mids)))]
    theta_star = float(0.5 * (order[pick + k - 1] + order[pick]))
    half_width = float(0.5 * (order[pick + k - 1] - order[pick]))
    return theta_star, half_width


def _fit_quadratic_wls(
    xs: np.ndarray,
    ys: np.ndarray,
    weights: np.ndarray,
    cond_limit: float = 1e4,
) -> Tuple[float, float]:
    """Fit ``y = theta1 * x + theta2 * x^2`` by weighted LS with linear fallback.

    Falls back to linear ``theta2 = 0`` when fewer than 3 distinct positive ``x``
    values exist, the dynamic range is narrow, or the scaled design matrix is
    ill-conditioned (addressing small-sample stability noted in PULLUP.md §3.7).
    """
    if len(xs) == 0:
        return 0.0, 0.0
    x = np.asarray(xs, dtype=np.float64)
    y = np.asarray(ys, dtype=np.float64)
    w = np.asarray(weights, dtype=np.float64)
    valid = (x > 0.0) & (w > 0.0)
    x, y, w = x[valid], y[valid], w[valid]
    if len(x) == 0:
        return 0.0, 0.0
    if np.allclose(y, 0.0, atol=1e-12):
        return 0.0, 0.0

    # Linear fit baseline.
    denom_lin = float(np.sum(w * x * x))
    if denom_lin <= 0.0:
        return 0.0, 0.0
    theta1_lin = float(np.sum(w * x * y) / denom_lin)

    uniq_x = np.unique(np.round(x, 6))
    x_max = float(np.max(x))
    x_min = float(np.min(x))
    if len(uniq_x) < 3 or x_max <= 0.0 or (x_max / max(x_min, 1e-9)) < 1.25:
        return theta1_lin, 0.0

    u = x / x_max
    sw = np.sqrt(w)
    design = np.column_stack([sw * u, sw * (u * u)])
    try:
        cond = float(np.linalg.cond(design))
    except np.linalg.LinAlgError:
        return theta1_lin, 0.0
    if not math.isfinite(cond) or cond > cond_limit:
        return theta1_lin, 0.0

    coef, _, _, _ = np.linalg.lstsq(design, sw * y, rcond=None)
    theta1 = float(coef[0] / x_max)
    theta2 = float(coef[1] / (x_max * x_max))
    if not (math.isfinite(theta1) and math.isfinite(theta2)):
        return theta1_lin, 0.0
    return theta1, theta2


def _eval_pullup_delta(
    x_a: float,
    theta1: float,
    theta2: float,
    theta_lms: float,
    x_in_max: float,
    max_ratio: float,
) -> float:
    """Evaluate fitted pull-up model without quadratic blow-up beyond inliers.

    Inside ``[0, x_in_max]`` evaluates ``theta1 * x + theta2 * x^2``; above
    ``x_in_max`` continues linearly with the boundary secant slope so
    quadratic curvature fitted on moderate peaks never explodes on high-RFU
    peaks.  Enforces sign consistency with ``theta_lms`` (preventing a curved
    parabola from flipping positive pull-up into fake negative pull-down) and
    caps ``|delta_h| <= max_ratio * x_a``.
    """
    if x_a <= 0.0:
        return 0.0
    if x_in_max > 0.0 and x_a > x_in_max:
        boundary_slope = theta1 + theta2 * x_in_max
        delta = boundary_slope * x_a
    else:
        delta = theta1 * x_a + theta2 * (x_a * x_a)

    # Guard against parabola sign inversion relative to the robust LMS slope.
    if theta_lms > 0.0 and delta < 0.0:
        delta = 0.0
    elif theta_lms < 0.0 and delta > 0.0:
        delta = 0.0

    cap = max_ratio * x_a
    if delta > cap:
        delta = cap
    elif delta < -cap:
        delta = -cap
    return float(delta)


def _ricker_l2_norm(sigma: float) -> float:
    """Exact discrete L2 norm of the LoG / Ricker operator at scale *sigma*."""
    s = max(float(sigma), 0.25)
    half = max(4, int(math.ceil(4.5 * s)))
    impulse = np.zeros(2 * half + 1, dtype=np.float64)
    impulse[half] = 1.0
    kernel = ricker_second_derivative(impulse, s)
    return float(np.linalg.norm(kernel))


def _gaussian_tail_value(
    peak_height: float,
    peak_pos: float,
    peak_fwhm: float,
    target_pos: float,
) -> float:
    """Evaluate Gaussian peak tail amplitude at *target_pos*."""
    sigma = max(float(peak_fwhm) / _FWHM_PER_SIGMA, 0.5)
    dz = (float(target_pos) - float(peak_pos)) / sigma
    if dz * dz > 50.0:
        return 0.0
    return float(abs(peak_height) * math.exp(-0.5 * dz * dz))


def _peak_signed_height(sig: np.ndarray, peak: dict) -> float:
    """Return signed height of *peak* from Track A signal or peak dict."""
    if "signed_height" in peak and peak["signed_height"] is not None:
        return float(peak["signed_height"])
    n = len(sig)
    if n > 0:
        idx = int(np.clip(round(float(peak["pos"])), 0, n - 1))
        lo = max(0, idx - 1)
        hi = min(n, idx + 2)
        seg = sig[lo:hi]
        best = float(seg[int(np.argmax(np.abs(seg)))])
        if best != 0.0:
            return best
    return float(peak.get("height", 0.0))


def evaluate_shape_guard(
    alpha_sig: np.ndarray,
    beta_sig: np.ndarray,
    alpha_peak: dict,
    beta_peak: dict,
    lag_dp: float,
    noise_beta: float,
    *,
    off_scale: bool = False,
    snr_threshold: float = DEFAULT_SHAPE_SNR,
    pos_snr_threshold: float = DEFAULT_POS_SHAPE_SNR,
    pos_shift_fwhm_frac: float = 0.25,
    pos_shift_min_dp: float = 1.0,
    min_corr: float = 0.90,
    residual_noise_mult: float = 3.0,
    fwhm_ratio_bounds: Tuple[float, float] = (0.72, 1.35),
    curv_ratio_bounds: Tuple[float, float] = (0.70, 1.35),
    sigma1_scale: float = 0.55,
    sigma2_scale: float = 0.90,
) -> dict:
    """Hook 2 (late, post-LMS veto barrier) using lag, residual, and 2-scale LoG.

    Strictly disabled for saturated (``off_scale``) primary peaks so clipped /
    M-shaped ("rabbit ears") artifacts are never misclassified as alleles.
    Sub-pixel position shift is checked from moderate SNR (``pos_snr_threshold``,
    default 3.0), while residual / second-derivative LoG checks require higher
    SNR (``snr_threshold``, default 6.0) where derivatives are not noise-dominated.
    """
    result = {
        "veto": False,
        "triggered": False,
        "reason": "",
        "reasons": [],
        "recommended_status": None,
        "delta_c": 0.0,
        "correlation": 1.0,
        "residual_max": 0.0,
        "residual_height": 0.0,
        "residual_pos": None,
        "curv_ratio": 1.0,
        "fwhm_ratio": 1.0,
    }
    if off_scale or bool(alpha_peak.get("saturated", False)):
        return result

    a_arr = np.asarray(alpha_sig, dtype=np.float64)
    b_arr = np.asarray(beta_sig, dtype=np.float64)
    n = min(len(a_arr), len(b_arr))
    if n < 7:
        return result

    pos_a = float(alpha_peak["pos"])
    pos_b = float(beta_peak["pos"])
    w_a = max(float(alpha_peak.get("fwhm", 4.0)), 1.0)
    w_b = max(float(beta_peak.get("fwhm", w_a)), 1.0)
    beta_signed_h = _peak_signed_height(b_arr, beta_peak)
    beta_h = abs(beta_signed_h)
    nb = max(float(noise_beta), 1e-6)
    snr = beta_h / nb
    if snr < pos_snr_threshold:
        return result

    reasons: List[str] = []

    # 1. Sub-pixel position consistency relative to systematic lag delta_{a->b}.
    # Does not rely on second derivatives, so valid from moderate SNR (>= 3).
    delta_c = abs((pos_b - pos_a) - float(lag_dp))
    result["delta_c"] = float(delta_c)
    pos_thr = max(pos_shift_fwhm_frac * w_a, pos_shift_min_dp)
    if delta_c > pos_thr:
        reasons.append("position_shift")

    if snr < snr_threshold:
        if reasons:
            result["veto"] = True
            result["triggered"] = True
            result["reasons"] = reasons
            result["reason"] = reasons[0]
            result["recommended_status"] = "uncertain"
        return result

    # Local windows on signed Track A signals.
    ext_half = max(int(math.ceil(2.5 * w_a)), 8)
    lo = max(0, int(round(pos_a)) - ext_half)
    hi = min(n, int(round(pos_a)) + ext_half + 1)
    if hi - lo < 7:
        return result

    t_ext = np.arange(lo, hi, dtype=np.float64)
    y_ext = b_arr[lo:hi]
    # Shift alpha profile by systematic lag delta_{a->b}.
    x_shift_ext = np.interp(
        t_ext - float(lag_dp),
        np.arange(len(a_arr), dtype=np.float64),
        a_arr,
    )

    core_mask = np.abs(t_ext - pos_a) <= max(1.1 * w_a, 3.0)
    if int(np.sum(core_mask)) < 5:
        core_mask = np.ones_like(t_ext, dtype=bool)
    t_core = t_ext[core_mask]
    y_core = y_ext[core_mask]
    x_core = x_shift_ext[core_mask]

    # 2. Local matched-shape correlation and structured residual e(t).
    denom = float(np.dot(x_core, x_core))
    k_hat = float(np.dot(y_core, x_core) / denom) if denom > 1e-12 else 0.0
    resid_ext = y_ext - k_hat * x_shift_ext
    resid_core = resid_ext[core_mask]

    yc = y_core - float(np.mean(y_core))
    xc = x_core - float(np.mean(x_core))
    norm_prod = float(np.linalg.norm(yc) * np.linalg.norm(xc))
    corr = float(np.dot(yc, xc) / norm_prod) if norm_prod > 1e-12 else 0.0
    abs_corr = abs(corr)
    result["correlation"] = float(corr)

    res_idx = int(np.argmax(np.abs(resid_core)))
    res_max = float(abs(resid_core[res_idx]))
    pos_res_idx = int(np.argmax(resid_core))
    pos_res_max = float(max(0.0, resid_core[pos_res_idx]))
    result["residual_max"] = res_max
    result["residual_height"] = pos_res_max
    result["residual_pos"] = float(t_core[pos_res_idx])

    res_amp_thr = max(residual_noise_mult * nb, 0.14 * beta_h)
    if (abs_corr < min_corr and res_max > residual_noise_mult * nb) or (
        res_max > res_amp_thr and abs_corr < 0.97
    ):
        reasons.append("residual_peak")

    # 3. Two-scale LoG / Ricker ("Mexican hat") analysis + FWHM consistency.
    sigma_a = max(w_a / _FWHM_PER_SIGMA, 0.8)
    sigma1 = max(0.6, sigma1_scale * sigma_a)
    sigma2 = max(0.9, sigma2_scale * sigma_a)

    sgn = 1.0 if beta_signed_h >= 0.0 else -1.0
    r1_b = sgn * ricker_second_derivative(y_ext, sigma1)
    r1_a = ricker_second_derivative(x_shift_ext, sigma1)
    r1_b_core = r1_b[core_mask]
    r1_a_core = r1_a[core_mask]

    log_noise1 = (nb / 4.0) * _ricker_l2_norm(sigma1)
    main_r1_b = float(np.max(r1_b_core)) if len(r1_b_core) else 0.0
    main_r1_a = float(np.max(r1_a_core)) if len(r1_a_core) else 0.0

    # Criterion 3a: hidden shoulder / multi-modality at narrow scale sigma1.
    if main_r1_b > 0.0:
        ht_thr_b = max(3.5 * log_noise1, 0.15 * main_r1_b)
        prom_thr_b = max(2.0 * log_noise1, 0.06 * main_r1_b)
        pks_b, _ = find_peaks(r1_b_core, height=ht_thr_b, prominence=prom_thr_b)

        ht_thr_a = max(0.15 * main_r1_a, 1e-9)
        prom_thr_a = max(0.06 * main_r1_a, 1e-9)
        pks_a, _ = find_peaks(r1_a_core, height=ht_thr_a, prominence=prom_thr_a)

        if len(pks_b) >= 2 and len(pks_a) <= 1:
            reasons.append("log_ricker_shoulder")

    # Also check LoG response of the matched-shape residual e(t) at sigma1.
    if "residual_peak" not in reasons and pos_res_max > residual_noise_mult * nb:
        r1_res = ricker_second_derivative(resid_ext, sigma1)[core_mask]
        if len(r1_res) and float(np.max(r1_res)) > max(
            4.0 * log_noise1, 0.16 * max(main_r1_b, 1e-9)
        ):
            reasons.append("residual_peak")

    # Criterion 3b: normalized curvature at main scale sigma2 & FWHM ratio.
    r2_a = ricker_second_derivative(x_shift_ext, sigma2)
    r2_b = ricker_second_derivative(y_ext, sigma2)
    idx_a_apex = int(np.argmin(np.abs(t_ext - (pos_a + float(lag_dp)))))
    idx_b_apex = int(np.argmin(np.abs(t_ext - pos_b)))
    xa_apex = float(x_shift_ext[idx_a_apex])
    yb_apex = float(y_ext[idx_b_apex])

    curv_ratio = 1.0
    if abs(xa_apex) > 1e-9 and abs(yb_apex) > 1e-9:
        ka = float(r2_a[idx_a_apex] / xa_apex)
        kb = float(r2_b[idx_b_apex] / yb_apex)
        if ka > 1e-9 and kb > 0.0:
            curv_ratio = kb / ka
    fwhm_ratio = w_b / w_a
    result["curv_ratio"] = float(curv_ratio)
    result["fwhm_ratio"] = float(fwhm_ratio)

    curv_bad = (
        curv_ratio < curv_ratio_bounds[0] or curv_ratio > curv_ratio_bounds[1]
    )
    fwhm_bad = (
        fwhm_ratio < fwhm_ratio_bounds[0] or fwhm_ratio > fwhm_ratio_bounds[1]
    )
    if curv_bad or (fwhm_bad and snr >= 10.0):
        reasons.append("curvature_fwhm_mismatch")

    if reasons:
        result["veto"] = True
        result["triggered"] = True
        result["reasons"] = reasons
        result["reason"] = reasons[0]
        if (
            ("residual_peak" in reasons or "log_ricker_shoulder" in reasons)
            and pos_res_max > residual_noise_mult * nb
        ):
            result["recommended_status"] = "partial"
        else:
            result["recommended_status"] = "uncertain"

    return result


def detect_pullup_channel_pair(
    alpha_sig: np.ndarray,
    beta_sig: np.ndarray,
    alpha_peaks: Sequence[dict],
    beta_peaks: Sequence[dict],
    noise_beta: float,
    *,
    off_scale: bool = False,
    analytical_threshold_beta: float = 0.0,
    exclude_alpha_indices: Optional[Set[int]] = None,
    min_pairs: int = DEFAULT_MIN_PAIRS,
    shape_guard: bool = True,
    pre_lms_shape_snr: float = DEFAULT_PRE_LMS_SHAPE_SNR,
    shape_snr: float = DEFAULT_SHAPE_SNR,
    max_ratio: Optional[float] = None,
) -> dict:
    """Run Goor et al. (2021) steps A–G for one directed pair ``alpha -> beta``.

    Returns
    -------
    dict
        ``{"model": {...}, "verdicts": {beta_peak_idx: {...}}}``
    """
    a_arr = np.asarray(alpha_sig, dtype=np.float64)
    b_arr = np.asarray(beta_sig, dtype=np.float64)
    nb = max(float(noise_beta), 1e-6)
    excluded_a = exclude_alpha_indices or set()
    ratio_cap = (
        float(max_ratio)
        if max_ratio is not None
        else (
            DEFAULT_MAX_OFF_SCALE_RATIO
            if off_scale
            else DEFAULT_MAX_IN_SCALE_RATIO
        )
    )

    # Keep only peaks matching the in-scale / off-scale regime.
    a_candidates = [
        p for p in alpha_peaks
        if bool(p.get("saturated", False)) == bool(off_scale)
    ]

    model_info = {
        "theta1": 0.0,
        "theta2": 0.0,
        "theta_lms": 0.0,
        "n_pairs": 0,
        "n_inliers": 0,
        "n_outliers": 0,
        "lag_dp": 0.0,
        "off_scale": bool(off_scale),
        "sufficient_data": False,
    }
    verdicts: Dict[int, dict] = {}
    if not a_candidates:
        return {"model": model_info, "verdicts": verdicts}

    # ── Step A: Classify alpha peaks into categories (a), (b), (c), (d) ──
    cat_a: List[dict] = []
    cat_a_pre_excluded: List[dict] = []
    cat_a_high_ratio: List[dict] = []
    cat_b: List[dict] = []
    cat_d: List[dict] = []

    for ap in a_candidates:
        a_idx = int(ap["index"])
        if a_idx in excluded_a:
            continue
        pos_a = float(ap["pos"])
        w_a = max(float(ap.get("fwhm", 4.0)), 1.0)
        # Align x_a with Track A signed scale for in-scale peaks so raw
        # DC/baseline offsets (noJBCD) never skew y_b / x_a.  For saturated
        # (off_scale) peaks keep the recovered flank height in ap["height"]
        # because raw a_arr is clipped at the ADC ceiling.
        if off_scale:
            x_a = float(ap.get("height", 0.0))
        else:
            x_signed = _peak_signed_height(a_arr, ap)
            x_a = x_signed if x_signed > 0.0 else float(ap.get("height", 0.0))
        if x_a <= 0.0:
            continue
        # Off-scale saturated plateaus can generate slightly offset pull-up
        # lobes ("rabbit ears"), so widen their coincidence window to 0.75*w_a.
        half_w = (0.75 * w_a) if off_scale else (0.5 * w_a)

        # Look for fitted beta peaks within [pos_a - half_w, pos_a + half_w].
        in_win = [
            bp for bp in beta_peaks
            if abs(float(bp["pos"]) - pos_a) <= half_w
        ]
        if in_win:
            bp = min(in_win, key=lambda p: abs(float(p["pos"]) - pos_a))
            y_b = _peak_signed_height(b_arr, bp)
            # Category (a) requires |y_b| < x_a; pairs above the physical bleed-
            # through ceiling ratio_cap cannot be pure pull-up (e.g. coinciding
            # full-height alleles or ladder rungs) so they are kept out of LMS
            # calibration and only receive partial correction if a valid model
            # is established from other peaks.
            if abs(y_b) < x_a:
                entry = {
                    "cat": "a",
                    "x": x_a,
                    "y": y_b,
                    "alpha_peak": ap,
                    "beta_peak": bp,
                    "beta_idx": int(bp["index"]),
                    "alpha_idx": a_idx,
                }
                if abs(y_b) / x_a > ratio_cap:
                    entry["pre_lms_composite"] = False
                    entry["high_ratio"] = True
                    cat_a_high_ratio.append(entry)
                    continue
                # Hook 1 (early, conservative, in-scale only): exclude obvious
                # composite peaks from LMS slope calibration (like cat (c)),
                # while keeping them for post-LMS partial/uncertain handling.
                is_pre_comp = False
                if shape_guard and not off_scale:
                    is_pre_comp, _ = detect_composite_peak_pre_lms(
                        b_arr,
                        ap,
                        bp,
                        nb,
                        off_scale=False,
                        snr_threshold=pre_lms_shape_snr,
                        alpha_sig=a_arr,
                    )
                if is_pre_comp:
                    entry["pre_lms_composite"] = True
                    cat_a_pre_excluded.append(entry)
                else:
                    entry["pre_lms_composite"] = False
                    cat_a.append(entry)
            continue

        # Not matched in window -> check Category (c) masking by a nearby peak.
        masked = False
        for bp in beta_peaks:
            tail = _gaussian_tail_value(
                float(bp.get("height", 0.0)),
                float(bp["pos"]),
                float(bp.get("fwhm", 4.0)),
                pos_a,
            )
            if tail > nb:
                masked = True
                break
        if masked:
            continue

        # Inspect raw signed beta signal in [pos_a - half_w, pos_a + half_w].
        lo = max(0, int(math.floor(pos_a - half_w)))
        hi = min(len(b_arr), int(math.ceil(pos_a + half_w)) + 1)
        if hi > lo:
            seg = b_arr[lo:hi]
            s_max = float(np.max(seg))
            s_min = float(np.min(seg))
            if (s_max - s_min) > nb:
                y_raw = s_max if abs(s_max) >= abs(s_min) else s_min
                if abs(y_raw) < x_a and (abs(y_raw) / x_a) <= ratio_cap:
                    cat_b.append({
                        "cat": "b",
                        "x": x_a,
                        "y": y_raw,
                        "alpha_peak": ap,
                        "beta_peak": None,
                        "beta_idx": None,
                        "alpha_idx": a_idx,
                    })
                    continue

        # Category (d): zero pull-up.
        cat_d.append({
            "cat": "d",
            "x": x_a,
            "y": 0.0,
            "alpha_peak": ap,
            "beta_peak": None,
            "beta_idx": None,
            "alpha_idx": a_idx,
        })

    all_matched_a = cat_a + cat_a_pre_excluded
    if not all_matched_a and not (cat_a_high_ratio and cat_b):
        return {"model": model_info, "verdicts": verdicts}

    # Build initial calibration set (Step A): cat_a + cat_b + cat_d with x >= m.
    seed = cat_a + cat_b
    # If Hook 1 excluded too many pairs and left seed + cat_d below min_pairs,
    # fall back by keeping them only if needed — otherwise keep Hook 1 active.
    if not seed:
        seed = list(cat_a_pre_excluded)
        cat_a_pre_excluded = []

    m_min_x = min(e["x"] for e in seed)
    calib = list(seed) + [e for e in cat_d if e["x"] >= m_min_x]
    cat_d_below = [e for e in cat_d if e["x"] < m_min_x]

    # ── Step B: Minimum sample count & reportable check ──
    if len(calib) < min_pairs:
        model_info["n_pairs"] = len(calib)
        for e in all_matched_a:
            reportable = (
                (analytical_threshold_beta > 0.0 and e["y"] >= analytical_threshold_beta)
                or (analytical_threshold_beta <= 0.0 and e["y"] > 0.0)
            )
            if reportable:
                verdicts[e["beta_idx"]] = {
                    "status": "uncertain",
                    "alpha_idx": e["alpha_idx"],
                    "delta_h": 0.0,
                    "shape_flag": bool(e.get("pre_lms_composite", False)),
                    "shape_reason": (
                        "pre_lms_composite"
                        if e.get("pre_lms_composite", False)
                        else "insufficient_pairs"
                    ),
                    "residual_height": None,
                }
        return {"model": model_info, "verdicts": verdicts}

    # ── Step C: Preliminary Q from 5 tallest peaks and SNR filtering ──
    calib_by_h = sorted(calib, key=lambda e: -e["x"])
    top5 = calib_by_h[:5]
    q_prelim = float(np.median([e["y"] / e["x"] for e in top5]))

    if abs(q_prelim) * max(e["x"] for e in calib) < nb:
        # Top peaks show no pull-up above noise (e.g. Fig. 3 scenario).
        model_info["n_pairs"] = len(calib)
        model_info["sufficient_data"] = True
        return {"model": model_info, "verdicts": verdicts}

    filtered = [e for e in calib if abs(q_prelim) * e["x"] >= nb]
    for e in cat_d_below:
        if abs(q_prelim) * e["x"] >= nb:
            filtered.append(e)

    if len(filtered) < min_pairs:
        model_info["n_pairs"] = len(filtered)
        for e in all_matched_a:
            reportable = (
                (analytical_threshold_beta > 0.0 and e["y"] >= analytical_threshold_beta)
                or (analytical_threshold_beta <= 0.0 and e["y"] > 0.0)
            )
            if reportable:
                verdicts[e["beta_idx"]] = {
                    "status": "uncertain",
                    "alpha_idx": e["alpha_idx"],
                    "delta_h": 0.0,
                    "shape_flag": bool(e.get("pre_lms_composite", False)),
                    "shape_reason": (
                        "pre_lms_composite"
                        if e.get("pre_lms_composite", False)
                        else "insufficient_pairs"
                    ),
                    "residual_height": None,
                }
        return {"model": model_info, "verdicts": verdicts}

    # ── Step D: Height-weighted 1D-LMS ──
    xs = np.array([e["x"] for e in filtered], dtype=np.float64)
    ys = np.array([e["y"] for e in filtered], dtype=np.float64)
    taus = ys / xs

    # Bounded SNR weights (1..3) preserve 50% breakdown point while favouring
    # high-SNR peaks (especially tall cat (b) and (d) peaks).
    x_med = max(float(np.median(xs)), 1.0)
    weights = np.clip(
        np.rint(np.sqrt(xs / x_med)), 1.0, 3.0
    ).astype(np.int64)

    theta_star, _half_w = _weighted_1d_lms(taus, weights)

    # ── Step E: Robust scale s (Eq. 3, corrected sqrt(W)) & outliers (Eq. 4) ──
    res_tau = taus - theta_star
    w_med_sq = float(np.median(res_tau * res_tau))
    n_pts = len(filtered)
    s_global = 1.4826 * (1.0 + 5.0 / max(n_pts - 2, 1)) * math.sqrt(w_med_sq)

    inlier_mask = np.zeros(n_pts, dtype=bool)
    for i in range(n_pts):
        s_floor = max(nb / max(float(xs[i]), 1.0), 1e-4)
        s_i = max(s_global, s_floor)
        if abs(float(res_tau[i])) / s_i <= 2.5:
            inlier_mask[i] = True

    if not np.any(inlier_mask):
        inlier_mask[:] = True

    # ── Step F: Quadratic WLS on inliers (with linear fallback) ──
    xs_in = xs[inlier_mask]
    ys_in = ys[inlier_mask]
    x_in_max = float(np.max(xs_in)) if len(xs_in) > 0 else 0.0
    theta1, theta2 = _fit_quadratic_wls(
        xs_in, ys_in, weights[inlier_mask].astype(float)
    )

    # Compute systematic inter-channel lag from inlier cat (a) pairs.
    inlier_lags = [
        float(filtered[i]["beta_peak"]["pos"])
        - float(filtered[i]["alpha_peak"]["pos"])
        for i in range(n_pts)
        if inlier_mask[i] and filtered[i]["cat"] == "a"
    ]
    lag_dp = float(np.median(inlier_lags)) if inlier_lags else 0.0

    model_info.update({
        "theta1": float(theta1),
        "theta2": float(theta2),
        "theta_lms": float(theta_star),
        "n_pairs": int(n_pts),
        "n_inliers": int(np.sum(inlier_mask)),
        "n_outliers": int(n_pts - int(np.sum(inlier_mask))),
        "lag_dp": lag_dp,
        "sufficient_data": True,
    })

    # Reject physically implausible slopes above ratio_cap, or models that
    # predict negligible pull-up everywhere (e.g. Fig. 3 all-zero inliers).
    preds_all = np.array([
        _eval_pullup_delta(
            float(xv), theta1, theta2, theta_star, x_in_max, ratio_cap
        )
        for xv in xs
    ], dtype=np.float64)
    if (abs(theta_star) > ratio_cap
            or float(np.max(np.abs(preds_all))) < nb):
        model_info["theta1"] = 0.0
        model_info["theta2"] = 0.0
        return {"model": model_info, "verdicts": verdicts}

    # ── Step G + Hook 2 (late morphological veto barrier) ──
    # Map calibration entries by beta_idx to know inlier/outlier status.
    calib_status: Dict[int, bool] = {}
    for i, e in enumerate(filtered):
        if e["cat"] == "a":
            calib_status[e["beta_idx"]] = bool(inlier_mask[i])

    for e in all_matched_a + cat_a_high_ratio:
        b_idx = e["beta_idx"]
        x_a = e["x"]
        y_b = e["y"]
        delta_h = _eval_pullup_delta(
            x_a, theta1, theta2, theta_star, x_in_max, ratio_cap
        )
        pre_comp = bool(e.get("pre_lms_composite", False))
        high_ratio = bool(e.get("high_ratio", False))

        # Check inlier vs outlier (also for cat_a peaks filtered out by Step C
        # or excluded pre-LMS by Hook 1 / ratio cap).
        if pre_comp or high_ratio or (abs(y_b) / x_a > ratio_cap):
            is_inlier = False
        elif b_idx in calib_status:
            is_inlier = calib_status[b_idx]
        else:
            s_floor = max(nb / max(x_a, 1.0), 1e-4)
            s_i = max(s_global, s_floor)
            is_inlier = abs((y_b / x_a) - theta_star) / s_i <= 2.5

        # Also check RFU residual against quadratic fit when the linear LMS
        # scale was tightened/zeroed (catches subtle alleles on clean lines).
        if is_inlier and abs(y_b - delta_h) > max(2.5 * nb, 0.25 * abs(delta_h)):
            # Verify via quadratic inlier residual spread before overriding.
            in_res_rfu = ys_in - np.array([
                _eval_pullup_delta(
                    float(xv), theta1, theta2, theta_star, x_in_max, ratio_cap
                )
                for xv in xs_in
            ], dtype=np.float64)
            rfu_scale = max(
                1.4826 * float(np.median(np.abs(in_res_rfu))), nb
            )
            if abs(y_b - delta_h) / rfu_scale > 2.5:
                is_inlier = False

        if pre_comp:
            # Hook 1 excluded from calibration -> evaluate Hook 2 to refine
            # residual height and never silently suppress as pure.
            guard = (
                evaluate_shape_guard(
                    a_arr, b_arr, e["alpha_peak"], e["beta_peak"],
                    lag_dp, nb, off_scale=off_scale, snr_threshold=shape_snr,
                )
                if (shape_guard and not off_scale)
                else {"triggered": False, "residual_height": 0.0}
            )
            res_h = float(guard.get("residual_height", 0.0))
            eff_delta = delta_h
            if delta_h > 0.0 and res_h > 3.0 * nb:
                eff_delta = min(delta_h, max(0.0, y_b - res_h))
            verdicts[b_idx] = {
                "status": "partial",
                "alpha_idx": e["alpha_idx"],
                "delta_h": float(eff_delta),
                "shape_flag": True,
                "shape_reason": "pre_lms_composite",
                "residual_height": res_h if res_h > 0.0 else None,
            }
            continue

        if is_inlier:
            # Candidate pure pull-up -> pass through Hook 2 (in-scale only).
            if shape_guard and not off_scale:
                guard = evaluate_shape_guard(
                    a_arr, b_arr, e["alpha_peak"], e["beta_peak"],
                    lag_dp, nb, off_scale=False, snr_threshold=shape_snr,
                )
                if guard["triggered"]:
                    rec = guard["recommended_status"] or "uncertain"
                    res_h = float(guard.get("residual_height", 0.0))
                    if rec == "partial":
                        # Pull-up contribution at the shifted allele position.
                        sigma_a = max(
                            float(e["alpha_peak"].get("fwhm", 4.0))
                            / _FWHM_PER_SIGMA,
                            0.5,
                        )
                        dc = float(guard["delta_c"])
                        att = math.exp(-0.5 * (dc / sigma_a) ** 2)
                        eff_delta = delta_h * att
                        if delta_h > 0.0 and res_h > 3.0 * nb:
                            eff_delta = min(eff_delta, max(0.0, y_b - res_h))
                        verdicts[b_idx] = {
                            "status": "partial",
                            "alpha_idx": e["alpha_idx"],
                            "delta_h": float(eff_delta),
                            "shape_flag": True,
                            "shape_reason": guard["reason"],
                            "residual_height": res_h,
                        }
                    else:
                        verdicts[b_idx] = {
                            "status": "uncertain",
                            "alpha_idx": e["alpha_idx"],
                            "delta_h": 0.0,
                            "shape_flag": True,
                            "shape_reason": guard["reason"],
                            "residual_height": res_h if res_h > 0.0 else None,
                        }
                    continue

            verdicts[b_idx] = {
                "status": "pure",
                "alpha_idx": e["alpha_idx"],
                "delta_h": float(delta_h),
                "shape_flag": False,
                "shape_reason": "",
                "residual_height": None,
            }
        else:
            # Outlier -> partial pull-up / pull-down; apply height correction.
            verdicts[b_idx] = {
                "status": "partial",
                "alpha_idx": e["alpha_idx"],
                "delta_h": float(delta_h),
                "shape_flag": False,
                "shape_reason": "",
                "residual_height": None,
            }

    return {"model": model_info, "verdicts": verdicts}


def analyze_pullup(
    channels: Dict[int, np.ndarray],
    peaks_by_channel: Dict[int, List[dict]],
    *,
    saturated_by_channel: Optional[Dict[int, Sequence[bool]]] = None,
    signed_channels: Optional[Dict[int, np.ndarray]] = None,
    noise_by_channel: Optional[Dict[int, float]] = None,
    analytical_thresholds=None,
    ils_channel: Optional[int] = None,
    ils_channels=None,
    min_pairs: int = DEFAULT_MIN_PAIRS,
    shape_guard: bool = True,
    pre_lms_shape_snr: float = DEFAULT_PRE_LMS_SHAPE_SNR,
    shape_snr: float = DEFAULT_SHAPE_SNR,
    baseline_window: int = 201,
) -> dict:
    """Run full multi-channel pull-up / pull-down analysis (Steps A–H).

    Parameters
    ----------
    channels : dict[int, ndarray]
        Mapping ``1-based channel -> raw (signed) electropherogram array``.
    peaks_by_channel : dict[int, list[dict]]
        Per-channel detected peaks; each dict must contain ``pos`` (dp),
        ``height`` (RFU), ``fwhm`` (dp), and optionally ``saturated`` (bool)
        and ``index`` (int, defaults to list position).
    saturated_by_channel : dict[int, sequence[bool]], optional
        Optional parallel saturation flags per channel (merged into peak dicts).
    signed_channels : dict[int, ndarray], optional
        Precomputed Track A signed signals; computed via
        :func:`compute_signed_signal` when omitted.
    noise_by_channel : dict[int, float], optional
        Precomputed static noise ``N_c`` per channel; estimated via
        :func:`estimate_channel_noise` when omitted.
    analytical_thresholds : float | dict[int, float], optional
        Minimum analytical RFU threshold (scalar for all channels or per-channel
        mapping; used in Step H for ``partial_below_rfu``).
    ils_channel : int, optional
        1-based index of the ILS channel.  ILS peaks participate as sources
        (``alpha``) but are never modified as targets (``beta``).
    min_pairs : int
        Minimum calibration pairs required per channel pair (default 4).
    shape_guard : bool
        Enable two-stage LoG / Ricker morphological protection for in-scale
        peaks (strictly disabled on off-scale peaks regardless of this flag).

    Returns
    -------
    dict
        ``{"peaks": {ch: [verdict, ...]}, "models": {...}, "noise": {...},
        "signed_channels": {...}}``
    """
    channel_ids = sorted(channels.keys())
    signed_map: Dict[int, np.ndarray] = {}
    noise_map: Dict[int, float] = {}
    norm_peaks: Dict[int, List[dict]] = {}

    for ch in channel_ids:
        if signed_channels is not None and ch in signed_channels:
            sig = np.asarray(signed_channels[ch], dtype=np.float64)
        else:
            sig = compute_signed_signal(
                channels[ch], baseline_window=baseline_window
            )
        signed_map[ch] = sig
        if noise_by_channel is not None and ch in noise_by_channel:
            noise_map[ch] = float(noise_by_channel[ch])
        else:
            _, n_est = estimate_channel_noise(sig)
            noise_map[ch] = float(n_est)

        sat_seq = (
            saturated_by_channel.get(ch)
            if saturated_by_channel is not None
            else None
        )
        pks = []
        for idx, p in enumerate(peaks_by_channel.get(ch, [])):
            pc = dict(p)
            pc["index"] = int(p.get("index", idx))
            if "pos" not in pc and "position" in pc:
                pc["pos"] = float(pc["position"])
            if sat_seq is not None and idx < len(sat_seq):
                pc["saturated"] = bool(sat_seq[idx])
            else:
                pc.setdefault("saturated", False)
            pc.setdefault("fwhm", 4.0)
            pks.append(pc)
        norm_peaks[ch] = pks

    if analytical_thresholds is None:
        thresholds: Dict[int, float] = {}
    elif isinstance(analytical_thresholds, dict):
        thresholds = {int(k): float(v) for k, v in analytical_thresholds.items()}
    else:
        thr_val = float(analytical_thresholds)
        thresholds = {ch: thr_val for ch in channel_ids}

    # Identify peaks in alpha that coincide with a strictly taller peak in some
    # other channel gamma (potential pull-up from a third channel; Step A).
    # Stored per (alpha, beta) exclusion when gamma != alpha and gamma != beta.
    def _excluded_alpha_for_pair(alpha: int, beta: int) -> Set[int]:
        excl: Set[int] = set()
        for ap in norm_peaks[alpha]:
            pos_a = float(ap["pos"])
            h_a = float(ap.get("height", 0.0))
            for gamma in channel_ids:
                if gamma == alpha or gamma == beta:
                    continue
                for gp in norm_peaks[gamma]:
                    h_g = float(gp.get("height", 0.0))
                    if h_g <= h_a * 1.25:
                        continue
                    w_g = max(float(gp.get("fwhm", 4.0)), 1.0)
                    half_g = (
                        0.75 * w_g
                        if bool(gp.get("saturated", False))
                        else 0.5 * w_g
                    )
                    if abs(pos_a - float(gp["pos"])) <= half_g:
                        excl.add(int(ap["index"]))
                        break
                if int(ap["index"]) in excl:
                    break
        return excl

    # Protected ILS channels: act as alpha sources, never suppressed as beta.
    protected_ils: Set[int] = set()
    if ils_channel is not None:
        protected_ils.add(int(ils_channel))
    if ils_channels is not None:
        for ch_id in ils_channels:
            protected_ils.add(int(ch_id))

    # Collect per-peak verdicts from all source channels.
    incoming: Dict[int, Dict[int, List[dict]]] = {
        ch: {int(p["index"]): [] for p in norm_peaks[ch]}
        for ch in channel_ids
    }
    models: Dict[Tuple[int, int, str], dict] = {}

    for off_scale in (False, True):
        mode_key = "off_scale" if off_scale else "in_scale"
        for alpha in channel_ids:
            if not norm_peaks[alpha]:
                continue
            for beta in channel_ids:
                if beta == alpha or beta in protected_ils:
                    continue
                if not norm_peaks[beta]:
                    continue
                excl = _excluded_alpha_for_pair(alpha, beta)
                res = detect_pullup_channel_pair(
                    signed_map[alpha],
                    signed_map[beta],
                    norm_peaks[alpha],
                    norm_peaks[beta],
                    noise_map[beta],
                    off_scale=off_scale,
                    analytical_threshold_beta=float(thresholds.get(beta, 0.0)),
                    exclude_alpha_indices=excl,
                    min_pairs=min_pairs,
                    # Hard invariant: off-scale NEVER uses morphological guard.
                    shape_guard=(shape_guard and not off_scale),
                    pre_lms_shape_snr=pre_lms_shape_snr,
                    shape_snr=shape_snr,
                )
                models[(alpha, beta, mode_key)] = res["model"]
                for b_idx, v in res["verdicts"].items():
                    v_copy = dict(v)
                    v_copy["alpha_channel"] = alpha
                    v_copy["mode"] = mode_key
                    incoming[beta][b_idx].append(v_copy)

    # ── Step H: Cumulative height correction & final peak status ──
    peaks_out: Dict[int, List[dict]] = {}
    for ch in channel_ids:
        thr = float(thresholds.get(ch, 0.0))
        ch_verdicts: List[dict] = []
        for p in norm_peaks[ch]:
            idx = int(p["index"])
            raw_h = float(p.get("height", 0.0))
            entries = incoming[ch].get(idx, [])
            if not entries:
                ch_verdicts.append({
                    "index": idx,
                    "status": "none",
                    "raw_height": raw_h,
                    "corrected_height": raw_h,
                    "pullup_delta": 0.0,
                    "sources": [],
                    "shape_flag": False,
                    "shape_reason": "",
                })
                continue

            sources = [
                (int(e["alpha_channel"]), int(e["alpha_idx"]), float(e["delta_h"]))
                for e in entries
                if e["status"] != "none"
            ]
            total_delta = float(sum(float(e["delta_h"]) for e in entries))
            shape_flag = any(bool(e.get("shape_flag", False)) for e in entries)
            shape_reasons = [
                e["shape_reason"]
                for e in entries
                if e.get("shape_reason")
            ]
            shape_reason = shape_reasons[0] if shape_reasons else ""
            statuses = {e["status"] for e in entries}

            if "pure" in statuses:
                status = "pure"
                corr_h = 0.0
            elif "partial" in statuses:
                corr_h = raw_h - total_delta
                if thr > 0.0 and corr_h < thr:
                    status = "partial_below_rfu"
                    corr_h = 0.0
                else:
                    status = "partial"
                    corr_h = max(0.0, corr_h)
            elif "uncertain" in statuses:
                status = "uncertain"
                corr_h = raw_h
            else:
                status = "none"
                corr_h = raw_h

            ch_verdicts.append({
                "index": idx,
                "status": status,
                "raw_height": raw_h,
                "corrected_height": float(corr_h),
                "pullup_delta": total_delta,
                "sources": sources,
                "shape_flag": shape_flag,
                "shape_reason": shape_reason,
            })
        peaks_out[ch] = ch_verdicts

    return {
        "peaks": peaks_out,
        "models": models,
        "noise": noise_map,
        "signed_channels": signed_map,
    }
