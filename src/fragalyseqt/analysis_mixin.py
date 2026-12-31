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

"""Peak detection, ILS sizing, allele binning, and batch analysis mixin."""

from concurrent.futures import ThreadPoolExecutor

from numpy import (
    abs as npabs,
    any as npany,
    around,
    array,
    concatenate,
    isnan as npisnan,
    multiply,
    transpose,
    where,
    zeros,
)
from numpy.polynomial.polynomial import Polynomial
from scipy.interpolate import splev, splrep
from scipy.signal import find_peaks

from .analysisprofiles import DEFAULT_PROFILE_NAME
from .filestate import FileState
from .jbcd import jbcd
from .ladderalign import align_ils_peaks
from .panelparser import assign_alleles
from .peakrefine import (
    recover_saturated_peaks,
    refine_peak_positions as _refine_peak_positions,
)
from .pullup import analyze_pullup
from .setvar import (
    set_knots,
    set_lsq_ord,
    set_spl_dgr,
    southern_fit_global,
    southern_fit_local,
)
from .stutterfilter import apply_stutter_filter


def _fq():
    """Return the main fragalyseqt module dynamically for monkeypatch parity."""
    from . import fragalyseqt
    return fragalyseqt


def _cross_channel_pullup_mask(peaks_dp, abif_raw, ils_key, dye_keys,
                               sat_threshold=20000, dp_tolerance=20):
    # Identify LIZ peaks that coincide (within ±dp_tolerance dp) with a
    # saturated peak (>= sat_threshold) in any other dye channel.  Such
    # peaks are spectral pull-up — a strong-fluorescence dye in another
    # channel leaks through the LIZ filter band — and should be removed
    # before ladder alignment.  Real ladder peaks never coincide with
    # saturation in another dye (the LIZ standard is the only source of
    # signal in the LIZ band at its anchor positions).
    #
    # Returns boolean ndarray of shape (len(peaks_dp),): True = pull-up.
    n = len(peaks_dp)
    mask = zeros(n, dtype=bool)
    other_data = []
    for key in dye_keys:
        if key == ils_key:
            continue
        try:
            arr = array(abif_raw[key], dtype=float)
        except (KeyError, TypeError):
            continue
        # Filter out short housekeeping arrays (DATA5-8 are voltage/current
        # logs, typically <600 samples; real channels are thousands long).
        if len(arr) > 100:
            other_data.append(arr)
    if not other_data:
        return mask
    for i, p in enumerate(peaks_dp):
        idx = int(round(float(p)))
        for ch in other_data:
            lo = max(0, idx - dp_tolerance)
            hi = min(len(ch), idx + dp_tolerance + 1)
            if ch[lo:hi].max() >= sat_threshold:
                mask[i] = True
                break
    return mask


class AnalysisMixin:
    """Mixin for Ui_MainWindow: peak calling, sizing, binning, and batching."""

    def findpeaks(self, state=None):
        fq = _fq()
        s = state if state is not None else self._state
        if s is None or s.readonly:
            return

        def _sizingerror():
            # In batch mode a failing tab must not stop the run or raise one
            # dialog per file: record it and let process_whole_batch() report
            # all failures once, at the end.
            if getattr(self, '_batch_mode', False):
                idx = (self.file_states.index(s)
                       if s in self.file_states else -1)
                if idx >= 0:
                    self._batch_failures.append(self.file_tab.tabText(idx))
            else:
                fq.msgbox("", fq.ifacemsg['wrongsizing'], 1)
            s.sizecall.setChecked(False)
            s.should_sizecall = False
            # Guard: tell reanalyse() not to re-trigger the auto-sizing that
            # just failed, otherwise panel_data being set would cause a loop.
            self._sizing_recovery = True
            self.reanalyse(s, explicit_sizecall=True)
            self._sizing_recovery = False

        # Detecting peaks and calculating peaks data.
        h = s.getheight.value()
        w = s.getwidth.value()
        p = s.getprominence.value()
        s.halfwin = s.gethalfwin.value()
        s.pkwlen = s.getpkwlen.value()
        _positions = []
        _heights = []
        _fwhms = []
        _channels = []
        _sizes = []
        _saturated = []
        s.ch = []
        s.farr = []
        s.lsq_order = 0
        s.issouthern = False
        spline = None
        spline_degree = 0
        func = None
        southern_func = None
        _bcd_cache = {}
        s.x_plot = list(range(1, len(s.abif_raw["DATA1"]) + 1))
        if s.should_sizecall:
            ILS_Name = s.ILS.currentText()
            Sizing_Method = s.SM.currentText()
            try:
                ils_channel = fq.size_standards[ILS_Name]['channel']
                ils_data = s.abif_raw[ils_channel]
                if s.do_BCD:
                    _, params = jbcd(ils_data, half_window=s.halfwin)
                    ils_data = params['signal']
                    _bcd_cache[ils_channel] = ils_data
                s.size_std = fq.size_standards[ILS_Name]['sizes']
                n_expected = len(s.size_std)
                h_initial, w_initial, p_initial = h, w, p
                # find_peaks needs a wider prominence/width window than BCD —
                # for overamplified samples BCD smoothes saturated peaks into
                # plateaus ~10–13 dp wide, and a small wlen makes scipy
                # underestimate their width so the width=4 filter drops real
                # alleles.  That's why pkwlen (default 50) is a separate
                # UI parameter from halfwin (which still drives BCD's
                # morphological window — default 15 keeps it narrow enough
                # for sharp Honor peaks at FWHM≈4).
                for _attempt in range(4):
                    ILSP = find_peaks(ils_data, height=h, width=w,
                                      prominence=p, wlen=s.pkwlen,
                                      rel_height=0.5)
                    if len(ILSP[0]) >= n_expected:
                        break
                    h = max(h // 2, 1)
                    p = max(p // 2, 1)
                    w = max(w // 2, 2)
                # Refine all detected ILS peak positions before alignment.
                all_refined = _refine_peak_positions(
                    ils_data, ILSP[0], raw_signal=s.abif_raw[ils_channel])
                all_heights = ILSP[1]['peak_heights']
                _dye_keys = [s.udatac[c] for c in s.dyerange]

                # Smart alignment: iterative polynomial refinement + DP.
                # Correctly handles the common mismatch where the actual CE run
                # used a longer protocol than the selected size standard
                # (e.g. full LIZ-600 run with a 60–460 definition selected).
                aligned_dp = align_ils_peaks(all_refined, s.size_std,
                                             all_heights)
                # Cross-channel pull-up mask (post-alignment).  Any anchor
                # whose chosen peak coincides (within ±20 dp) with a
                # saturated peak in another dye is spectral bleed-through,
                # not a real ladder anchor — NaN it.  Applied post-align so
                # the pattern matcher gets full context; trimming pull-up
                # peaks pre-align caused the window to shift to noise.
                if not npisnan(aligned_dp).all():
                    _valid = ~npisnan(aligned_dp)
                    _pu = _cross_channel_pullup_mask(
                        aligned_dp[_valid], s.abif_raw, ils_channel,
                        _dye_keys)
                    if _pu.any():
                        _idxs = where(_valid)[0]
                        for _i, _is_pu in zip(_idxs, _pu):
                            if _is_pu:
                                aligned_dp[_i] = float('nan')

                # Quality-driven retry.  The count-based loop above can exit
                # with enough peaks numerically yet still miss narrow real
                # ladder anchors (FWHM ~4 dp) because of the width filter.
                # If more than half the sizes come back as NaN, re-run peak
                # detection with width=3 and keep whichever result has fewer
                # NaN anchors.  Width=3 is the sweet spot: tight enough to
                # reject 1-2 dp electrical-noise spikes but loose enough to
                # accept FWHM-3.x peaks the default width=4 silently drops.
                if (int(npisnan(aligned_dp).sum()) > n_expected // 2
                        and w_initial > 3):
                    hr, wr, pr = h_initial, 3, p_initial
                    for _attempt in range(4):
                        ILSP_r = find_peaks(ils_data, height=hr, width=wr,
                                            prominence=pr, wlen=s.pkwlen,
                                            rel_height=0.5)
                        if len(ILSP_r[0]) >= n_expected:
                            break
                        hr = max(hr // 2, 1)
                        pr = max(pr // 2, 1)
                        wr = max(wr // 2, 2)
                    refined_r = _refine_peak_positions(
                        ils_data, ILSP_r[0],
                        raw_signal=s.abif_raw[ils_channel])
                    heights_r = ILSP_r[1]['peak_heights']
                    aligned_r = align_ils_peaks(refined_r, s.size_std,
                                                heights_r)
                    if not npisnan(aligned_r).all():
                        _valid_r = ~npisnan(aligned_r)
                        _pu_r = _cross_channel_pullup_mask(
                            aligned_r[_valid_r], s.abif_raw, ils_channel,
                            _dye_keys)
                        if _pu_r.any():
                            _idxs_r = where(_valid_r)[0]
                            for _ir, _is_pu_r in zip(_idxs_r, _pu_r):
                                if _is_pu_r:
                                    aligned_r[_ir] = float('nan')
                    if (int(npisnan(aligned_r).sum())
                            < int(npisnan(aligned_dp).sum())):
                        aligned_dp = aligned_r
                        ILSP = ILSP_r
                        h, w, p = hr, wr, pr

                nan_mask = npisnan(aligned_dp)
                sz_std_arr = array(s.size_std)
                if nan_mask.all():
                    # No confident anchors at all — fall back to the
                    # legacy "take the last n_expected peaks" heuristic.
                    beginning_index = len(ILSP[0]) - n_expected
                    ladder_peaks = _refine_peak_positions(
                        ils_data, ILSP[0][beginning_index:],
                        raw_signal=s.abif_raw[ils_channel])
                    _size_std_used = sz_std_arr
                else:
                    # Per-size NaN means that size could not be matched
                    # to a peak with confidence; drop those entries and
                    # let the sizing method work on a partial ladder.
                    ladder_peaks = aligned_dp[~nan_mask]
                    _size_std_used = sz_std_arr[~nan_mask]
                # Stash the actual anchor dp positions so the downstream
                # ILS-stamping pass labels only the real anchors, not any
                # non-anchor peak whose interpolated size happens to fall
                # within ±0.5 nt of a ladder size.
                s.ladder_peaks_dp = array(ladder_peaks, dtype=float)

                if 'spline' in Sizing_Method:
                    spline_degree = set_spl_dgr(Sizing_Method)
                    knots = set_knots(Sizing_Method, ladder_peaks,
                                      spline_degree)
                if spline_degree != 0:
                    spline = splrep(ladder_peaks, _size_std_used,
                                    k=spline_degree, t=knots)
                    s.x_plot = around(splev(s.x_plot, spline), 3)
                elif 'order' in Sizing_Method:
                    s.lsq_order = set_lsq_ord(Sizing_Method)
                    func = Polynomial.fit(ladder_peaks, _size_std_used,
                                          s.lsq_order)
                    s.x_plot = around(func(array(s.x_plot)), 3)
                elif 'Southern' in Sizing_Method:
                    s.issouthern = True
                    southern_func = (southern_fit_local
                                     if 'Local' in Sizing_Method
                                     else southern_fit_global)
                    s.x_plot = around(southern_func(
                        ladder_peaks, _size_std_used, s.x_plot), 3)
            except (ValueError, TypeError, KeyError):
                _sizingerror()
                return
        # By default, find_peaks function measures width at half maximum of
        # height.  But explicit is always better than implicit, so it is
        # specified clearly.
        if s.do_BCD:
            def _bcd_channel(chnum):
                key = s.udatac[chnum]
                if key in _bcd_cache:
                    return _bcd_cache[key]
                _, params = jbcd(s.abif_raw[key], half_window=s.halfwin)
                return params['signal']
            with ThreadPoolExecutor() as executor:
                s.ch = list(executor.map(_bcd_channel, s.dyerange))
        else:
            for chnum in s.dyerange:
                s.ch.append(array(s.abif_raw[s.udatac[chnum]], dtype=float))

        def _detect_peaks(chnum):
            return find_peaks(s.ch[chnum], height=h, width=w, prominence=p,
                              wlen=s.pkwlen, rel_height=0.5)
        with ThreadPoolExecutor() as executor:
            chP = list(executor.map(_detect_peaks, s.dyerange))
        for chnum in s.dyerange:
            int_pos = chP[chnum][0]
            raw_ch = s.abif_raw[s.udatac[chnum]]
            refined_pos = _refine_peak_positions(
                s.ch[chnum], int_pos, raw_signal=raw_ch)
            ch_heights = chP[chnum][1]['peak_heights']
            ch_fwhms = chP[chnum][1]['widths']
            # Recover true apex of clipped/saturated peaks from their unclipped
            # flanks; flat-top / ADC-ceiling detection runs on raw_ch (pre-jBCD)
            # so a tilted jBCD baseline cannot strip the saturated flag, while
            # Gaussian flank fitting runs on s.ch[chnum].
            refined_pos, ch_heights, ch_fwhms, ch_sat = recover_saturated_peaks(
                s.ch[chnum], int_pos, refined_pos, ch_heights, ch_fwhms,
                raw_signal=raw_ch)
            _positions.append(refined_pos)
            _heights.append(ch_heights)
            _fwhms.append(ch_fwhms)
            _saturated.append(ch_sat)
            if s.should_sizecall and len(refined_pos) != 0:
                if spline_degree != 0:
                    _sizes.append(splev(refined_pos, spline))
                elif s.issouthern:
                    _sizes.append(southern_func(
                        ladder_peaks, _size_std_used, refined_pos))
                else:
                    _sizes.append(func(refined_pos))
            _channels.append([chnum + 1] * len(chP[chnum][0]))  # 1-based index
        s.peakpositions = concatenate(_positions) if _positions else array([])
        s.peakheights = concatenate(_heights) if _heights else array([])
        s.peakfwhms = concatenate(_fwhms) if _fwhms else array([])
        s.peakchannels = concatenate(_channels) if _channels else array([])
        s.peaksizes = concatenate(_sizes) if _sizes else array([])
        s.peaksaturated = (concatenate(_saturated) if _saturated
                           else array([], dtype=bool))
        if len(s.peaksizes) > 0:
            valid = s.peaksizes >= 0
            s.peakpositions = s.peakpositions[valid]
            s.peakheights = s.peakheights[valid]
            s.peakfwhms = s.peakfwhms[valid]
            s.peakchannels = s.peakchannels[valid]
            s.peaksizes = s.peaksizes[valid]
            s.peaksaturated = s.peaksaturated[valid]
        # Calculate areas from full-precision values, then round everything.
        s.peakareas = around(multiply(s.peakheights, s.peakfwhms) * 1.0645, 2)
        s.peaksizes = around(s.peaksizes, 2)
        s.peakheights = around(s.peakheights, 2)
        s.peakheights_raw = s.peakheights.copy()
        s.peakspu = [0] * len(s.peakchannels)
        s.peakfwhms = around(s.peakfwhms, 2)

    def hide_ch(self):
        s = self._state
        if s is None:
            return
        checkBox = self.sender()
        s.show_channels[checkBox.number] = 0 if checkBox.isChecked() else 1
        if s.abif_raw is None:
            return
        self.replot()

    def retab(self, state=None):
        fq = _fq()
        self.findpeaks(state)
        s = state if state is not None else self._state
        if s is None:
            return
        if not s.readonly:
            # Identify the ILS channel (1-based index) so its peaks are
            # labelled "ILS" rather than going through allele binning.
            try:
                ils_channel = s.udatac.index(
                    fq.size_standards[s.ILS.currentText()]['channel']) + 1
            except (ValueError, KeyError):
                ils_channel = None
            # Allele binning — only meaningful if sizes exist and a panel is
            # selected.  Unmatched peaks get 'OL' (off ladder); if no panel
            # is loaded the column is left blank so it doesn't clutter the
            # view.
            panel_name = s.panel_combo.currentText()
            if (s.panel_data and panel_name in s.panel_data
                    and len(s.peaksizes) > 0):
                s.peakalleles = assign_alleles(
                    s.peaksizes, s.peakchannels, s.panel_data[panel_name])
            else:
                s.peakalleles = [''] * len(s.peakchannels)
            # Stamp ILS peaks after binning.  Only peaks whose dp position
            # actually matches a ladder anchor's dp are labelled 'ILS';
            # other LIZ peaks (including those whose interpolated bp falls
            # close to a ladder size by coincidence) get 'OL'.
            if (ils_channel is not None and len(s.peaksizes) > 0
                    and s.ladder_peaks_dp is not None
                    and len(s.ladder_peaks_dp) > 0):
                anchors_dp = array(s.ladder_peaks_dp, dtype=float)
                new_alleles = []
                for ch, dp_pos, a in zip(s.peakchannels, s.peakpositions,
                                         s.peakalleles):
                    if int(ch) != ils_channel:
                        new_alleles.append(a)
                    elif npany(npabs(float(dp_pos) - anchors_dp) <= 0.5):
                        new_alleles.append('ILS')
                    else:
                        new_alleles.append('OL')
                s.peakalleles = new_alleles
            elif ils_channel is not None and len(s.peaksizes) > 0:
                # Fall back to the size-based check when no anchor dp list
                # is available (e.g. read-only DB load before re-analysis).
                ils_sizes_arr = array(s.size_std, dtype=float)
                new_alleles = []
                for ch, sz, a in zip(s.peakchannels, s.peaksizes,
                                     s.peakalleles):
                    if int(ch) != ils_channel:
                        new_alleles.append(a)
                    elif npany(npabs(float(sz) - ils_sizes_arr) <= 0.5):
                        new_alleles.append('ILS')
                    else:
                        new_alleles.append('OL')
                s.peakalleles = new_alleles
            # Cross-channel pull-up / pull-down analysis (Track A on raw
            # signed abif_raw, independent of jBCD Track B).  Always runs on
            # multi-channel data after binning and ILS stamping and before
            # height thresholding, stutter filtering, and homozygote filtering
            # so pure pull-up artifacts are suppressed and partial/pull-down
            # heights are corrected before downstream calls.
            min_ht = int(s.allele_min_height.value())
            n_peaks = len(s.peakchannels)
            if len(s.peakheights_raw) != n_peaks:
                s.peakheights_raw = array(s.peakheights, dtype=float)
            else:
                s.peakheights = s.peakheights_raw.copy()
            s.peakpullup = ['none'] * n_peaks
            s.peakpullup_shape = [False] * n_peaks
            s.peakspu = [0] * n_peaks
            s.peakheights_corrected = array(s.peakheights_raw, dtype=float)
            effective_heights = s.peakheights_raw
            if (len(s.dyerange) >= 2 and n_peaks > 0
                    and s.abif_raw is not None):
                # Exclude the primer-front / dye-blob zone from pull-up
                # calibration and height correction while keeping a safety
                # buffer left of the first analytical mark (panel min_size -
                # 20 bp, or first ILS anchor - 15 bp, floored at 45 bp) for
                # anomalous early migrations.
                min_pullup_bp = None
                if (s.should_sizecall
                        and len(s.peaksizes) == len(s.peakchannels)):
                    panel_mins = []
                    if s.panel_data and panel_name in s.panel_data:
                        for m_info in s.panel_data[panel_name].values():
                            if (isinstance(m_info, dict)
                                    and 'min_size' in m_info):
                                try:
                                    mv = float(m_info['min_size'])
                                    if mv > 0.0:
                                        panel_mins.append(mv)
                                except (TypeError, ValueError):
                                    pass
                    if panel_mins:
                        first_bp = min(panel_mins)
                        min_pullup_bp = (
                            max(45.0, first_bp - 20.0)
                            if first_bp > 45.0
                            else max(0.0, first_bp - 10.0)
                        )
                    elif s.size_std:
                        ils_mins = [
                            float(v) for v in s.size_std
                            if v is not None and float(v) > 0.0
                        ]
                        if ils_mins:
                            first_ils = min(ils_mins)
                            min_pullup_bp = (
                                max(45.0, first_ils - 15.0)
                                if first_ils > 45.0
                                else max(0.0, first_ils - 10.0)
                            )

                raw_channels = {
                    chnum + 1: array(s.abif_raw[s.udatac[chnum]], dtype=float)
                    for chnum in s.dyerange
                }
                peaks_by_ch = {ch_id: [] for ch_id in raw_channels}
                for i in range(len(s.peakchannels)):
                    if (min_pullup_bp is not None
                            and float(s.peaksizes[i]) < min_pullup_bp):
                        continue
                    ch_id = int(s.peakchannels[i])
                    if ch_id not in peaks_by_ch:
                        continue
                    peaks_by_ch[ch_id].append({
                        'index': i,
                        'pos': float(s.peakpositions[i]),
                        'height': float(s.peakheights_raw[i]),
                        'fwhm': float(s.peakfwhms[i]),
                        'saturated': (bool(s.peaksaturated[i])
                                      if i < len(s.peaksaturated) else False),
                    })
                pu_res = analyze_pullup(
                    channels=raw_channels,
                    peaks_by_channel=peaks_by_ch,
                    analytical_thresholds=float(min_ht),
                    ils_channel=ils_channel,
                    shape_guard=True,
                )
                pu_status = ['none'] * n_peaks
                pu_shape = [False] * n_peaks
                corr_h = array(s.peakheights_raw, dtype=float)
                for ch_verdicts in pu_res['peaks'].values():
                    for v in ch_verdicts:
                        idx = int(v['index'])
                        pu_status[idx] = v['status']
                        pu_shape[idx] = bool(v.get('shape_flag', False))
                        corr_h[idx] = float(v['corrected_height'])
                s.peakpullup = pu_status
                s.peakpullup_shape = pu_shape
                s.peakspu = [
                    1 if st in ('pure', 'partial', 'partial_below_rfu') else 0
                    for st in pu_status
                ]
                s.peakheights_corrected = around(corr_h, 2)
                # Unified A1 height/area policy:
                # - 'partial': publish pull-up/pull-down corrected height and
                #   recomputed Gaussian area in Peak Height / Peak Area.
                # - 'pure', 'partial_below_rfu', 'uncertain', 'none': retain
                #   measured height and area (raw heights stay in
                #   s.peakheights_raw for plot label anchoring).
                s.peakheights = s.peakheights_raw.copy()
                for idx_p, st_p in enumerate(pu_status):
                    if st_p == 'partial':
                        h_corr = float(s.peakheights_corrected[idx_p])
                        s.peakheights[idx_p] = h_corr
                        if (idx_p < len(s.peakfwhms)
                                and idx_p < len(s.peakareas)):
                            s.peakareas[idx_p] = round(
                                h_corr * float(s.peakfwhms[idx_p]) * 1.0645,
                                2,
                            )
                effective_heights = s.peakheights_corrected
                # Suppress pure pull-up and partial-below-RFU alleles on
                # non-ILS channels so they never leak into stutter filtering,
                # homozygote calls, CODIS/DDEM export, or profile comparison.
                s.peakalleles = [
                    '' if (a != 'ILS' and st in ('pure', 'partial_below_rfu'))
                    else a
                    for a, st in zip(s.peakalleles, s.peakpullup)
                ]
            # Height threshold — blank alleles on non-ILS peaks below minimum.
            s.peakalleles = [
                a if (a in ('ILS', 'OL') or float(h) >= min_ht) else ''
                for a, h in zip(s.peakalleles, effective_heights)
            ]
            # Stutter filtering — runs after binning, ILS stamping, and pull-up.
            if (s.panel_data and panel_name in s.panel_data
                    and len(s.peaksizes) > 0):
                s.peakalleles = apply_stutter_filter(
                    s.peaksizes, effective_heights, s.peakchannels,
                    s.peakalleles, s.panel_data[panel_name], s.Dye,)
            # Homozygote minimum height — blank the single allele of a locus
            # when it falls below the threshold after stutter filtering.
            homo_min = int(s.homo_min_height.value())
            if homo_min > 0 and any(s.peakalleles):
                marker_peaks = {}
                for i, (allele, ht) in enumerate(
                        zip(s.peakalleles, effective_heights)):
                    if not allele or allele in ('OL', 'ILS') or ':' not in allele:
                        continue
                    marker = allele.split(':', 1)[0]
                    marker_peaks.setdefault(marker, []).append((i, float(ht)))
                new_alleles = list(s.peakalleles)
                for peaks in marker_peaks.values():
                    if len(peaks) == 1:
                        idx, ht = peaks[0]
                        if ht < homo_min:
                            new_alleles[idx] = ''
                s.peakalleles = new_alleles
        # Convert 1-based channel indices to dye names for display.
        ch_names = [s.Dye[int(ch) - 1] if 0 < int(ch) <= len(s.Dye)
                    else str(ch) for ch in s.peakchannels]
        rowcount = len(s.peakchannels)
        s.table_widget.setRowCount(rowcount)
        basic_data = [ch_names, s.peakpositions, s.peakheights,
                      s.peakfwhms, s.peakareas]
        headers = ['Peak Channel', 'Peak Position\n(Datapoints)',
                   'Peak Height', 'Peak FWHM', 'Peak Area\n(Datapoints)']
        if len(s.peaksizes) <= 0:
            basic_data.append(["NaN"] * len(s.peakchannels))
        else:
            basic_data.append(s.peaksizes)
        headers.append('Peak Size')
        basic_data.append(s.peakalleles)
        headers.append('Allele')
        # Unified SPU column (always shown): 1 if spectral pull-up/pull-down
        # was confirmed (pure, partial, partial_below_rfu), 0 otherwise
        # (none or unconfirmed/uncertain).
        spu_col = (
            [int(bool(x)) for x in s.peakspu]
            if len(s.peakspu) == rowcount
            else [0] * rowcount
        )
        basic_data.append(spu_col)
        headers.append('SPU')
        # Saturated column (only when some peak clipped): the Height/FWHM/Area
        # of marked peaks are Gaussian-flank estimates, not measured values.
        if len(s.peaksaturated) and bool(npany(s.peaksaturated)):
            basic_data.append(['Y' if x else '' for x in s.peaksaturated])
            headers.append('Saturated')
        s.table_widget.setData(transpose(basic_data))
        s.table_widget.setHorizontalHeaderLabels(headers)
        s.table_widget.resizeColumnsToContents()

    def process_whole_batch(self):
        fq = _fq()
        source = self._state
        if source is None:
            return
        # SizeCall is a momentary trigger, not a persistent toggle: reanalyse()
        # consumes it and unchecks the button, so by the time this runs
        # isChecked() is almost always already False.  Reading it directly used
        # to send sizecall=False to every tab, and the only thing left that
        # could still switch sizing on was the "panel is selected" branch in
        # reanalyse() -- which is why batch processing appeared to do nothing
        # at all unless a panel had been picked.  Take the observable result
        # instead: sized peaks on the source tab mean the user asked for
        # sizing, so batch now works with no panel loaded too (e.g. when the
        # samples are only being measured for fragment size).
        selected_profile = (
            source.profile_combo.currentData()
            if source.profile_combo is not None else None
        )
        want_sizing = (
            source.sizecall.isChecked()
            or len(source.peaksizes) > 0
            or (selected_profile is not None
                and selected_profile != DEFAULT_PROFILE_NAME)
        )
        params = {
            'height': source.getheight.value(),
            'width': source.getwidth.value(),
            'prominence': source.getprominence.value(),
            'halfwin': source.gethalfwin.value(),
            'pkwlen': source.getpkwlen.value(),
            'bcd': source.bcd.isChecked(),
            'ils': source.ILS.currentText(),
            'sm': source.SM.currentText(),
            'sizecall': want_sizing,
            'panel': source.panel_combo.currentText(),
            'allele_min_height': source.allele_min_height.value(),
            'homo_min_height': source.homo_min_height.value(),
            'channels': list(source.show_channels),
            'profile': selected_profile,
        }
        current_idx = self.file_tab.currentIndex()
        # Batch mode: a failing tab must not abort the run, and a sizing error
        # must not raise one modal dialog per tab -- failures are collected and
        # reported once at the end.
        self._batch_mode = True
        self._batch_failures = []
        try:
            for i, t in enumerate(self.file_states):
                if i == current_idx or t.readonly or t.abif_raw is None:
                    continue
                try:
                    self._apply_batch_params(t, params)
                    self.reanalyse(t, explicit_sizecall=True)
                except Exception:
                    self._batch_failures.append(self.file_tab.tabText(i))
        finally:
            self._batch_mode = False
            failures = self._batch_failures
            self._batch_failures = []
        if failures:
            fq.msgbox("", fq.ifacemsg['wrongsizing'] + "\n\n"
                      + "\n".join(dict.fromkeys(failures)), 1)

    def _apply_batch_params(self, t, params):
        # Copy the source tab's analysis settings onto tab `t` without
        # firing each widget's own reanalyse() slot; the caller runs a
        # single reanalyse() afterwards.
        widgets = [t.getheight, t.getwidth, t.getprominence, t.gethalfwin,
                   t.getpkwlen, t.bcd, t.ILS, t.SM, t.sizecall, t.panel_combo,
                   t.allele_min_height, t.homo_min_height]
        for w in widgets:
            w.blockSignals(True)
        for cb in t.hidech:
            cb.blockSignals(True)
        try:
            t.getheight.setValue(params['height'])
            t.getwidth.setValue(params['width'])
            t.getprominence.setValue(params['prominence'])
            t.gethalfwin.setValue(params['halfwin'])
            t.getpkwlen.setValue(params['pkwlen'])
            t.bcd.setChecked(params['bcd'])
            t.do_BCD = params['bcd']
            t.ILS.setCurrentText(params['ils'])
            t.SM.setCurrentText(params['sm'])
            t.sizecall.setChecked(params['sizecall'])
            t.panel_combo.setCurrentText(params['panel'])
            t.allele_min_height.setValue(params['allele_min_height'])
            t.homo_min_height.setValue(params['homo_min_height'])
            for ch_idx, cb in enumerate(t.hidech):
                if ch_idx >= len(params['channels']):
                    break
                hidden = not params['channels'][ch_idx]
                cb.setChecked(hidden)
                t.show_channels[ch_idx] = params['channels'][ch_idx]
        finally:
            for w in widgets:
                w.blockSignals(False)
            for cb in t.hidech:
                cb.blockSignals(False)
        profile_name = params.get('profile')
        if profile_name is not None and t.profile_combo is not None:
            idx = self._find_profile_combo_index(t.profile_combo, profile_name)
            if idx >= 0:
                t.profile_combo.blockSignals(True)
                try:
                    t.profile_combo.setCurrentIndex(idx)
                finally:
                    t.profile_combo.blockSignals(False)
            else:
                self._populate_profile_combo(
                    t.profile_combo, selected_name=profile_name)

    def setbcd(self):
        s = self._state
        if s is None:
            return
        s.do_BCD = self.sender().isChecked()
        self.reanalyse()

    def reanalyse(self, state=None, explicit_sizecall=False):
        fq = _fq()
        if not isinstance(state, FileState):
            state = None
        s = state if state is not None else self._state
        if s is None or s.readonly or s.abif_raw is None:
            return
        s.should_sizecall = False
        if s.sizecall.isChecked():
            s.should_sizecall = True
            s.sizecall.setChecked(False)
        elif (not explicit_sizecall
              and not getattr(self, '_sizing_recovery', False)
              and len(s.peaksizes) > 0):
            s.should_sizecall = True
        # If a panel is loaded, sizing must run so allele assignment has
        # fragment sizes to work with. Skip this if we are already in a
        # recovery pass after a sizing error (_sizing_recovery flag set by
        # _sizingerror()), which would otherwise cause infinite recursion.
        if s.panel_data:
            if (s.panel_combo.currentText() != fq.ifacemsg["nopanel"]
                    and not s.should_sizecall
                    and not getattr(self, '_sizing_recovery', False)):
                s.should_sizecall = True
        self.retab(s)
        self.replot(s)
        s.should_sizecall = False
