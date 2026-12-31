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

# Sub-datapoint peak-position refinement.
#
# scipy.signal.find_peaks only ever reports the INTEGER index of a local
# maximum, so every peak position carries up to +-0.5 dp of quantisation
# error.  Refining to sub-datapoint precision reduces quantisation noise in
# the ILS sizing curve and in sample-peak sizes — a second-order but free
# precision/reproducibility gain that matters most for microvariant edges and
# for run-to-run sizing SD.
#
# This implementation is "smart" in three ways over a naive 3-point parabola:
#   1. Log-parabolic interpolation.  CE peaks are approximately Gaussian, and
#      a Gaussian is exactly parabolic in log space — interpolating log(y)
#      removes the small systematic bias a raw-value parabola has on Gaussian
#      peaks.  Falls back to a plain parabola when any of the three samples is
#      non-positive (e.g. after baseline subtraction).
#   2. Flat-top / saturation handling.  When a peak clips at the ADC ceiling
#      its apex samples are tied, and find_peaks places the "position" on the
#      FIRST tied sample — biasing it left by up to half the plateau width
#      (often several dp).  The apex of a clipped/flat-topped peak is estimated
#      as the CENTRE of the plateau instead.  This is instrument-agnostic (it
#      detects a flat top rather than hard-coding a 32767 vs 65767 ceiling).
#      Note: this recovers POSITION only — the true height/area of a clipped
#      peak is unrecoverable from the apex samples and is left unchanged.
#   3. Robustness clamp.  The true apex of a genuine local maximum lies within
#      +-0.5 sample of the discrete max; a parabola vertex beyond that interval
#      signals noise or an asymmetric shoulder, so the integer position is kept
#      rather than letting noise throw the estimate outside the sample step.

from collections import namedtuple

from numpy import array, log, exp, sqrt, polyfit, polyval, zeros, float64

# Feature toggle (A/B): set False to keep integer find_peaks positions.
REFINE_PEAKS = True

# FWHM = 2*sqrt(2*ln2) * sigma for a Gaussian.
_FWHM_PER_SIGMA = 2.3548200450309493

# A sample within this fraction of the apex value counts as part of a flat top.
_FLAT_REL = 1e-3
# Number of consecutive at-ceiling samples that defines a clipped/flat peak.
_MIN_PLATEAU_SAMPLES = 3
# Standard 16-bit ADC ceilings (signed int16: 32767, unsigned uint16: 65535)
# used to catch narrow 1-2 sample ceiling hits in raw instrument traces.
_ADC_CEILINGS = ((32760.0, 32768.0), (65525.0, 65536.0))
# Minimum amplitude for treating a 2-sample tie at the channel maximum as clip.
_TWO_SAMPLE_MAX_MIN_RFU = 10000.0


def _plateau_bounds(det_sig, peak_index, flat_rel=_FLAT_REL):
    """Return ``(lo, hi, anchor, yc)`` for the flat-top plateau around *peak_index*.

    If *det_sig* differs slightly from the peak-detection trace (e.g. raw ABIF
    vs jBCD baseline-subtracted trace), snaps *anchor* to the local maximum
    within ``[peak_index - 1, peak_index + 1]`` so an angled baseline cannot
    push the plateau test off the raw flat top.
    """
    n = len(det_sig)
    p = int(peak_index)
    anchor = p
    if 0 < p < n - 1:
        local = det_sig[p - 1:p + 2]
        anchor = p - 1 + int(local.argmax())
    yc = float(det_sig[anchor])
    thr = yc - max(abs(yc) * flat_rel, 1.0)
    lo = anchor
    while lo - 1 >= 0 and det_sig[lo - 1] >= thr:
        lo -= 1
    hi = anchor
    while hi + 1 < n and det_sig[hi + 1] >= thr:
        hi += 1
    return lo, hi, anchor, yc


def _is_narrow_ceiling_clip(yc, run, channel_max, flat_rel=_FLAT_REL):
    """Detect 1-2 sample ADC-ceiling clipping without flagging normal peaks.

    Catches two real-world cases missed by ``run >= 3``:
      1. The peak touches a standard 16-bit ADC ceiling (32767 or 65535) AND
         the channel itself never exceeds that ceiling (so 32-bit / .frf traces
         that legitimately exceed 32767 are never falsely flagged).
      2. Two adjacent samples tie at the channel's global maximum at high RFU
         (>= 10 000 RFU), catching non-standard hardware ADC ceilings.
    """
    if yc <= 0.0:
        return False
    for lo_ceil, hi_ceil in _ADC_CEILINGS:
        if lo_ceil <= yc <= hi_ceil and channel_max <= hi_ceil:
            return True
    if run >= 2 and yc >= _TWO_SAMPLE_MAX_MIN_RFU:
        tol = max(abs(channel_max) * flat_rel, 1.0)
        if yc >= channel_max - tol:
            return True
    return False


def refine_peak_positions(signal, positions, raw_signal=None):
    # Return sub-datapoint-refined float positions for each integer peak index
    # in *positions*, given the channel *signal*.  When *raw_signal* is given
    # (e.g. raw ABIF before jBCD baseline subtraction), flat-top plateau
    # detection runs on *raw_signal* so a tilted baseline cannot hide clipping.
    sig = array(signal, dtype=float64)
    det_sig = array(raw_signal, dtype=float64) if raw_signal is not None else sig
    pos = array(positions)
    refined = pos.astype(float64)
    if not REFINE_PEAKS or len(pos) == 0:
        return refined
    n = len(sig)
    use_raw = (len(det_sig) == n)
    for k in range(len(pos)):
        p = int(pos[k])
        if p <= 0 or p >= n - 1:
            continue  # edge peak — cannot form a 3-point window
        # ── flat-top / saturated peak → plateau centre ──────────────────────
        lo, hi, _, _ = _plateau_bounds(det_sig if use_raw else sig, p)
        if hi - lo + 1 >= _MIN_PLATEAU_SAMPLES:
            refined[k] = (lo + hi) / 2.0
            continue
        # ── log-parabolic (Gaussian-exact) else plain parabola ──────────────
        yl, yc, yr = sig[p - 1], sig[p], sig[p + 1]
        if yl > 0.0 and yc > 0.0 and yr > 0.0:
            a, b, c = log(yl), log(yc), log(yr)
        else:
            a, b, c = yl, yc, yr
        denom = a - 2.0 * b + c
        if denom == 0.0:
            continue  # degenerate (flat) — keep integer position
        delta = 0.5 * (a - c) / denom
        if -0.5 <= delta <= 0.5:
            refined[k] = p + delta
        # else: vertex outside the sample interval → noise/shoulder, keep int
    return refined


# ── Saturated / clipped-peak height recovery ────────────────────────────────
#
# When a peak rails at the ADC ceiling the apex samples are flattened, so the
# measured height (the ceiling value) and the find_peaks half-max width are
# both wrong.  The UNCLIPPED flank samples still lie on the underlying
# Gaussian, and ln(y) of a Gaussian is exactly a parabola in x — so a
# log-quadratic least-squares fit to those flanks recovers the true apex
# position (mu), width (sigma → FWHM/area) and height (A = the vertex value).
#
# This is an EXTRAPOLATION whose error grows with clipping severity, so the
# estimator REFUSES (returns None) when it cannot be trusted: too few flank
# samples, a non-concave fit, an apex outside the plateau, an implausibly large
# extrapolation, or a poor log-space fit.  Saturated peaks rise far above the
# baseline, so baseline offset is negligible and ignored.

ClippedPeakFit = namedtuple(
    "ClippedPeakFit", "position height fwhm sigma n_flank rms")


def recover_clipped_peak(signal, peak_index, flat_rel=_FLAT_REL,
                         min_plateau=_MIN_PLATEAU_SAMPLES,
                         min_flank_per_side=2, max_flank_per_side=8,
                         max_extrapolation=30.0, max_rms=0.15,
                         raw_signal=None, _channel_max=None):
    # Recover the true apex of a clipped/saturated peak from its unclipped
    # flanks, or return None when the peak is not clipped or the estimate is
    # not trustworthy.  When *raw_signal* is provided, plateau bounds and ADC
    # ceiling detection run on *raw_signal* (immune to jBCD baseline tilt),
    # while flanks are fitted on *signal* so recovered height matches the
    # baseline-corrected scale of the channel.
    sig = array(signal, dtype=float64)
    n = len(sig)
    p = int(peak_index)
    if p <= 0 or p >= n - 1:
        return None
    det_sig = (array(raw_signal, dtype=float64)
               if raw_signal is not None and len(raw_signal) == n else sig)
    lo, hi, anchor, raw_ceiling = _plateau_bounds(det_sig, p, flat_rel=flat_rel)
    if raw_ceiling <= 0.0:
        return None
    run = hi - lo + 1
    if run < min_plateau:
        ch_max = (float(_channel_max) if _channel_max is not None
                  else float(det_sig.max()))
        if not _is_narrow_ceiling_clip(raw_ceiling, run, ch_max,
                                       flat_rel=flat_rel):
            return None  # not a flat-topped/clipped peak

    ceiling = float(sig[lo:hi + 1].max())
    if ceiling <= 0.0:
        return None
    flank_thr = ceiling - max(abs(ceiling) * flat_rel, 1.0)

    # Collect strictly-decreasing, positive, below-ceiling flank samples.
    def _flank(start, step):
        out = []
        i = start
        prev = flank_thr
        while 0 <= i < n and len(out) < max_flank_per_side:
            y = float(sig[i])
            if y <= 0.0 or y >= prev:
                break  # baseline reached, or rising into a neighbouring peak
            out.append((i, y))
            prev = y
            i += step
        return out

    left = _flank(lo - 1, -1)
    right = _flank(hi + 1, 1)
    if len(left) < min_flank_per_side or len(right) < min_flank_per_side:
        return None

    xs = array([x for x, _ in left] + [x for x, _ in right], dtype=float64)
    ys = array([y for _, y in left] + [y for _, y in right], dtype=float64)
    # Centre x on the plateau to keep the quadratic well-conditioned.
    x0 = float(anchor)
    xc = xs - x0
    ln_y = log(ys)
    a, b, c = polyfit(xc, ln_y, 2)
    if a >= 0.0:
        return None  # not concave — not a real peak shape
    mu = x0 - b / (2.0 * a)
    sigma = sqrt(-1.0 / (2.0 * a))
    height = float(exp(c - b * b / (4.0 * a)))
    # Sanity gates.
    if not (lo - 1.0 <= mu <= hi + 1.0):
        return None
    if height <= ceiling or height > ceiling * max_extrapolation:
        return None
    rms = float(sqrt(((polyval([a, b, c], xc) - ln_y) ** 2).mean()))
    if rms > max_rms:
        return None
    return ClippedPeakFit(mu, height, _FWHM_PER_SIGMA * sigma, sigma,
                          len(left) + len(right), rms)


def recover_saturated_peaks(signal, int_positions, refined_positions,
                            heights, fwhms, raw_signal=None):
    # For each peak, recover the true apex of clipped peaks.  Returns
    # (positions, heights, fwhms, saturated_mask) where non-clipped peaks keep
    # their refined position / measured height / measured width, and clipped
    # peaks recoverable from their flanks get the Gaussian-fit apex (better
    # position), true height and true FWHM.  Clipped peaks that cannot be
    # recovered are still flagged saturated but keep their measured values.
    #
    # When *raw_signal* is provided (e.g. raw ABIF before jBCD), flat-top and
    # ADC-ceiling detection run on *raw_signal* so jBCD's sloped baseline
    # cannot strip the saturated flag from clipped peaks.
    sig = array(signal, dtype=float64)
    det_sig = (array(raw_signal, dtype=float64)
               if raw_signal is not None and len(raw_signal) == len(sig)
               else sig)
    pos = array(refined_positions, dtype=float64).copy()
    H = array(heights, dtype=float64).copy()
    F = array(fwhms, dtype=float64).copy()
    sat = zeros(len(int_positions), dtype=bool)
    if len(int_positions) == 0 or len(sig) == 0:
        return pos, H, F, sat
    ch_max = float(det_sig.max())
    for k in range(len(int_positions)):
        p = int(int_positions[k])
        if p <= 0 or p >= len(sig) - 1:
            continue
        lo, hi, _, raw_yc = _plateau_bounds(det_sig, p)
        run = hi - lo + 1
        is_clipped = (
            run >= _MIN_PLATEAU_SAMPLES
            or _is_narrow_ceiling_clip(raw_yc, run, ch_max)
        )
        if not is_clipped:
            continue
        sat[k] = True  # clipped (flagged even if not recoverable)
        fit = recover_clipped_peak(
            sig, p, raw_signal=det_sig, _channel_max=ch_max)
        if fit is not None:
            pos[k] = fit.position
            H[k] = fit.height
            F[k] = fit.fwhm
    return pos, H, F, sat
