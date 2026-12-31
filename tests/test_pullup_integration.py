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

"""End-to-end integration tests for cross-channel pull-up filtering in FragalyseQt."""

import os
import numpy as np
import pytest

pytest.importorskip("pyqtgraph")

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from fragalyseqt.codisexport import extract_loci  # noqa: E402
from fragalyseqt.comparison import allele_calls_from_state  # noqa: E402
from fragalyseqt.fragalyseqt import FileState  # noqa: E402
from fragalyseqt.main import FragalyseApp  # noqa: E402

_FWHM_PER_SIGMA = 2.3548200450309493
_SAMPLE_HID = os.path.join(
    os.path.dirname(__file__),
    "..",
    "docs",
    "TEST_FILES",
    "NIST",
    "Single_Source",
    "Promega PowerPlex Fusion 6C",
    "PPF6C_2800M.hid",
)


def _gauss(t, center, height, fwhm=6.0):
    sigma = fwhm / _FWHM_PER_SIGMA
    return height * np.exp(-0.5 * ((t - center) / sigma) ** 2)


def _build_synthetic_2ch_signals():
    """Create a 2-channel electropherogram with:
    - 5 pure linear 5% pull-up peaks (ch1 -> ch2) at dp 200..800,
    - 1 partial pull-up (coinciding real allele +1500 RFU in ch2) at dp 950,
    - 1 shifted minor allele (+2.2 dp from ch1 apex, composite peak) at dp 1100.
    """
    rng = np.random.default_rng(123)
    length = 1400
    t = np.arange(length, dtype=np.float64)
    ch1 = rng.normal(0.0, 1.0, size=length)
    ch2 = rng.normal(0.0, 1.0, size=length)

    theta = 0.05
    pure_specs = [
        (200.0, 4000.0),
        (350.0, 6000.0),
        (500.0, 8000.0),
        (650.0, 10000.0),
        (800.0, 12000.0),
    ]
    for pos, h in pure_specs:
        ch1 += _gauss(t, pos, h, fwhm=6.0)
        ch2 += _gauss(t, pos, theta * h, fwhm=6.0)

    # Partial pull-up at dp 950: ch1=7000 -> pull-up=350 + real allele 1500 = 1850
    ch1 += _gauss(t, 950.0, 7000.0, fwhm=6.0)
    ch2 += _gauss(t, 950.0, theta * 7000.0 + 1500.0, fwhm=6.0)

    # Shifted minor allele at dp 1102.0 (+2.0 dp from ch1 apex at 1100):
    # height ~305 RFU matches expected 5% pull-up (300 RFU), so amplitude-only
    # LMS treats it as an inlier and only the LoG / shape guard rescues it.
    ch1 += _gauss(t, 1100.0, 6000.0, fwhm=6.0)
    ch2 += _gauss(t, 1102.0, 305.0, fwhm=6.0)

    return ch1, ch2


def _attach_synthetic_tab(window, title="synth_pullup.fsa"):
    ch1, ch2 = _build_synthetic_2ch_signals()
    st = FileState()
    st.abif_raw = {
        "DATA1": ch1.tolist(),
        "DATA2": ch2.tolist(),
        "Dye#1": 2,
        "DyeN1": "FAM",
        "DyeN2": "JOE",
    }
    st.udatac = ["DATA1", "DATA2"]
    st.dyerange = range(2)
    st.Dye = ["blue", "green"]
    st.x_plot = list(range(1, len(ch1) + 1))

    tab_w = window._create_tab_content(st)
    window.file_states.append(st)
    window.file_tab.addTab(tab_w, title)
    window.file_tab.setCurrentWidget(tab_w)
    return st


def _attach_synthetic_panel(st, panel_name="_PullupTestPanel"):
    panel_def = {
        "D3S1358": {
            "dye": "blue",
            "min_size": 150.0,
            "max_size": 1200.0,
            "stutter": [],
            "alleles": [
                {"label": "10", "size": 200.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "11", "size": 350.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "12", "size": 500.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "13", "size": 650.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "14", "size": 800.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "15", "size": 950.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "16", "size": 1100.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
            ],
        },
        "TH01": {
            "dye": "green",
            "min_size": 150.0,
            "max_size": 1200.0,
            "stutter": [],
            "alleles": [
                {"label": "20", "size": 200.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "21", "size": 350.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "22", "size": 500.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "23", "size": 650.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "24", "size": 800.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "25", "size": 950.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "26", "size": 1101.5, "left_bin": 3.0, "right_bin": 3.0, "virtual": False},
            ],
        },
    }
    st.panel_data = dict(st.panel_data or {})
    st.panel_data[panel_name] = panel_def
    st.panel_combo.blockSignals(True)
    st.panel_combo.addItem(panel_name)
    st.panel_combo.setCurrentText(panel_name)
    st.panel_combo.blockSignals(False)


def _run_synthetic_pipeline(window, st, *, sized=True):
    st.should_sizecall = False
    st.sizecall.blockSignals(True)
    st.sizecall.setChecked(False)
    st.sizecall.blockSignals(False)
    window.findpeaks(st)
    # Use 1 dp == 1 bp synthetic sizing so allele binning and min_pullup_bp run
    # deterministically after the real findpeaks() / jBCD / saturation stages.
    st.peaksizes = np.around(st.peakpositions.copy(), 2)
    st.should_sizecall = bool(sized)
    orig_findpeaks = window.findpeaks
    window.findpeaks = lambda _state=None: None
    try:
        window.retab(st)
    finally:
        window.findpeaks = orig_findpeaks


@pytest.fixture
def main_window(qapp):
    window = FragalyseApp()
    window.show()
    yield window
    if window._soap_server is not None:
        window._soap_server.stop()
        window._soap_server = None
    if window._db is not None:
        window._db.close()
    if window._refdb is not None:
        window._refdb.close()
    window.close()
    window.deleteLater()
    qapp.processEvents()


def test_pullup_active_by_default_suppresses_pure_corrects_partial_and_guards_shape(main_window):
    st = _attach_synthetic_tab(main_window)
    assert not hasattr(st, "do_pullup")
    assert not hasattr(st, "pullup_cb")
    assert not hasattr(st, "do_pullup_shape_guard")
    assert not hasattr(st, "pullup_shape_cb")

    _attach_synthetic_panel(st)
    _run_synthetic_pipeline(main_window, st)

    # Locate green and blue channel peaks by position.
    green_by_pos = {}
    blue_by_pos = {}
    for i in range(len(st.peakchannels)):
        pos_key = round(float(st.peakpositions[i]) / 50.0) * 50
        if int(st.peakchannels[i]) == 2:
            green_by_pos[pos_key] = i
        elif int(st.peakchannels[i]) == 1:
            blue_by_pos[pos_key] = i

    # Clean primary blue peaks have SPU=0 and untouched heights.
    for pos in (200, 350, 500, 650, 800, 950, 1100):
        idx_b = blue_by_pos[pos]
        assert st.peakspu[idx_b] == 0
        assert st.peakheights[idx_b] == pytest.approx(
            float(st.peakheights_raw[idx_b]), abs=0.01
        )

    # Pure pull-up peaks (200..800 dp) must be suppressed cleanly with SPU=1
    # while preserving measured Peak Height / Area (Variant A1).
    for pos in (200, 350, 500, 650, 800):
        idx = green_by_pos[pos]
        assert st.peakpullup[idx] == "pure"
        assert st.peakspu[idx] == 1
        assert st.peakheights_corrected[idx] == 0.0
        assert st.peakalleles[idx] == ""
        assert st.peakheights_raw[idx] > 150.0
        assert st.peakheights[idx] == pytest.approx(
            float(st.peakheights_raw[idx]), abs=0.01
        )

    # Partial pull-up at 950 dp: raw ~1850 preserved in peakheights_raw,
    # Variant A1 publishes corrected ~1500 in peakheights and recomputed area,
    # SPU=1, allele preserved.
    idx_partial = green_by_pos[950]
    assert st.peakpullup[idx_partial] == "partial"
    assert st.peakspu[idx_partial] == 1
    assert 1800.0 <= st.peakheights_raw[idx_partial] <= 1900.0
    assert 1420.0 <= st.peakheights_corrected[idx_partial] <= 1580.0
    assert st.peakheights[idx_partial] == pytest.approx(
        float(st.peakheights_corrected[idx_partial]), abs=0.01
    )
    expected_area = round(
        float(st.peakheights[idx_partial]) * float(st.peakfwhms[idx_partial]) * 1.0645,
        2,
    )
    assert st.peakareas[idx_partial] == pytest.approx(expected_area, abs=0.02)
    assert st.peakalleles[idx_partial] == "TH01:25"

    # Composite shifted minor allele near 1100 dp must NOT be suppressed as pure
    # pull-up when Mexican-hat (LoG) shape guard is active: downgraded to
    # 'partial' with attenuated height correction, SPU=1, and allele preserved.
    idx_shifted = green_by_pos[1100]
    assert st.peakpullup[idx_shifted] == "partial"
    assert st.peakpullup_shape[idx_shifted] is True
    assert st.peakspu[idx_shifted] == 1
    assert st.peakheights[idx_shifted] == pytest.approx(
        float(st.peakheights_corrected[idx_shifted]), abs=0.01
    )
    assert st.peakheights[idx_shifted] < float(st.peakheights_raw[idx_shifted])
    assert st.peakalleles[idx_shifted] == "TH01:26"

    # Downstream CODIS/DDEM export and profile comparison must exclude pure pull-up
    # and keep partial + shape-rescued alleles.
    loci = extract_loci(st)
    assert loci["TH01"] == ["25", "26"]
    calls = {c.marker: c for c in allele_calls_from_state(st)}
    assert {calls["TH01"].allele1, calls["TH01"].allele2} == {"25", "26"}

    # GUI peak table exposes a single always-present SPU (0/1) column and A1 heights.
    table_headers = [
        st.table_widget.horizontalHeaderItem(c).text()
        for c in range(st.table_widget.columnCount())
    ]
    assert "SPU" in table_headers
    assert "Pull-up" not in table_headers
    assert "Corrected\nHeight" not in table_headers
    t_spu_col = table_headers.index("SPU")
    t_ht_col = table_headers.index("Peak Height")
    assert st.table_widget.item(blue_by_pos[200], t_spu_col).text() == "0"
    assert st.table_widget.item(green_by_pos[200], t_spu_col).text() == "1"
    assert st.table_widget.item(idx_partial, t_spu_col).text() == "1"
    assert st.table_widget.item(idx_shifted, t_spu_col).text() == "1"
    assert float(st.table_widget.item(idx_partial, t_ht_col).text()) == pytest.approx(
        float(st.peakheights[idx_partial]), abs=0.01
    )

    # CSV export includes unified SPU (0/1) column (no Pull-up / Corrected Height)
    # and A1 Peak Height / Peak Area values.
    header, rows = main_window._build_csv_data(st)
    assert "SPU" in header
    assert "Pull-up" not in header
    assert "Corrected Height" not in header
    spu_col = header.index("SPU")
    ht_col = header.index("Peak Height")
    area_col = header.index("Peak Area (Datapoints)")
    assert int(rows[green_by_pos[200]][spu_col]) == 1
    assert int(rows[idx_partial][spu_col]) == 1
    assert int(rows[idx_shifted][spu_col]) == 1
    assert int(rows[blue_by_pos[200]][spu_col]) == 0
    assert float(rows[idx_partial][ht_col]) == pytest.approx(
        float(st.peakheights[idx_partial]), abs=0.01
    )
    assert float(rows[idx_partial][area_col]) == pytest.approx(
        float(st.peakareas[idx_partial]), abs=0.02
    )

    # Plot labels: anchor partial peak at raw curve height (~1850), and keep size
    # label for suppressed pure pull-up peaks even when allele labels are ON.
    from fragalyseqt import fragalyseqt as fq

    st.allele_labels_btn.setChecked(True)
    main_window.replot(st)
    label_items = [
        item
        for item in st.plot_widget.plotItem.items
        if isinstance(item, fq.TextItem)
    ]
    partial_labels = [
        item for item in label_items if item.toPlainText() == "TH01:25"
    ]
    assert len(partial_labels) == 1
    assert partial_labels[0].pos().y() == pytest.approx(
        float(st.peakheights_raw[idx_partial]), abs=0.01
    )
    pure_size_text = f"{float(st.peaksizes[green_by_pos[200]]):.2f}"
    pure_labels = [
        item for item in label_items if item.toPlainText() == pure_size_text
    ]
    assert len(pure_labels) >= 1


def test_spu_column_always_present_even_with_zero_pullups(main_window):
    """GUI table and CSV always include the binary SPU column (all 0s when clean)."""
    rng = np.random.default_rng(321)
    length = 600
    t = np.arange(length, dtype=np.float64)
    ch1 = rng.normal(0.0, 1.0, size=length) + _gauss(t, 200.0, 3000.0, fwhm=6.0)
    ch2 = rng.normal(0.0, 1.0, size=length) + _gauss(t, 400.0, 2500.0, fwhm=6.0)

    st = FileState()
    st.abif_raw = {
        "DATA1": ch1.tolist(),
        "DATA2": ch2.tolist(),
        "Dye#1": 2,
        "DyeN1": "FAM",
        "DyeN2": "JOE",
    }
    st.udatac = ["DATA1", "DATA2"]
    st.dyerange = range(2)
    st.Dye = ["blue", "green"]
    st.x_plot = list(range(1, length + 1))

    tab_w = main_window._create_tab_content(st)
    main_window.file_states.append(st)
    main_window.file_tab.addTab(tab_w, "clean_no_pu.fsa")
    main_window.file_tab.setCurrentWidget(tab_w)
    _run_synthetic_pipeline(main_window, st, sized=True)

    assert len(st.peakspu) == len(st.peakchannels)
    assert all(v == 0 for v in st.peakspu)
    table_headers = [
        st.table_widget.horizontalHeaderItem(c).text()
        for c in range(st.table_widget.columnCount())
    ]
    assert "SPU" in table_headers
    header, rows = main_window._build_csv_data(st)
    assert "SPU" in header
    spu_col = header.index("SPU")
    assert all(int(r[spu_col]) == 0 for r in rows)


def test_session_readonly_restore_preserves_spu_and_a1_heights(main_window, tmp_path):
    """Saving a session and restoring read-only preserves SPU flags and A1 heights/areas."""
    from fragalyseqt.database import SQLiteBackend

    old_db = main_window._db
    main_window._db = SQLiteBackend(str(tmp_path / "spu_session.db"))
    if old_db is not None:
        old_db.close()

    dummy_file = tmp_path / "synth_pullup.fsa"
    dummy_file.write_bytes(b"ABIF_SYNTHETIC_SPU_TEST")

    st = _attach_synthetic_tab(main_window)
    st.file_path = str(dummy_file)
    _attach_synthetic_panel(st)
    _run_synthetic_pipeline(main_window, st)

    sid = main_window._do_save_session("spu_ro_roundtrip")
    main_window._do_open_session(sid, readonly=True)
    ro = main_window.file_states[-1]
    assert ro.readonly is True
    assert list(ro.peakspu) == list(st.peakspu)
    assert np.allclose(ro.peakheights, st.peakheights, atol=0.01)
    assert np.allclose(ro.peakareas, st.peakareas, atol=0.02)
    assert ro.peakalleles == st.peakalleles
    ro_headers = [
        ro.table_widget.horizontalHeaderItem(c).text()
        for c in range(ro.table_widget.columnCount())
    ]
    assert "SPU" in ro_headers
    ro_csv_hdr, ro_csv_rows = main_window._build_csv_data(ro)
    assert "SPU" in ro_csv_hdr
    ro_spu_col = ro_csv_hdr.index("SPU")
    assert [int(r[ro_spu_col]) for r in ro_csv_rows] == list(st.peakspu)


def test_real_nist_hid_runs_cleanly_with_always_on_pullup(main_window):
    if not os.path.isfile(_SAMPLE_HID):
        pytest.skip("NIST PPF6C_2800M.hid test fixture unavailable")

    main_window._load_file(_SAMPLE_HID)
    st = main_window.file_states[-1]
    assert len(st.peakpullup) == len(st.peakchannels)
    assert len(st.peakheights_corrected) == len(st.peakchannels)
    assert len(st.peakpullup_shape) == len(st.peakchannels)
    assert not hasattr(st, "do_pullup_shape_guard")
    assert not hasattr(st, "pullup_shape_cb")


def test_primer_front_excluded_while_early_migration_buffer_is_filtered(main_window):
    """Peaks in the primer front (< panel_min - 20 bp) are excluded from
    pull-up calibration/correction, while anomalous early-migration peaks
    inside the safety buffer [min_pullup_bp, panel_min) are still filtered."""
    rng = np.random.default_rng(77)
    length = 1100
    t = np.arange(length, dtype=np.float64)
    ch1 = rng.normal(0.0, 1.0, size=length)
    ch2 = rng.normal(0.0, 1.0, size=length)

    theta = 0.05
    # Giant primer-front dye blob at 30 dp (30 bp < min_pullup_bp=60 bp) with
    # completely unrelated high ch2 signal — must NOT corrupt pull-up model or
    # receive altered corrected height.
    ch1 += _gauss(t, 30.0, 20000.0, fwhm=6.0)
    ch2 += _gauss(t, 30.0, 12000.0, fwhm=6.0)

    # Anomalous early migration at 70 dp (70 bp: left of panel min_size=80 bp,
    # inside the 20 bp safety buffer [60, 80)) with true 5% pull-up.
    ch1 += _gauss(t, 70.0, 8000.0, fwhm=6.0)
    ch2 += _gauss(t, 70.0, theta * 8000.0, fwhm=6.0)

    # Five clean in-panel calibration peaks at 200..800 dp.
    for pos, h in [
        (200.0, 4000.0),
        (350.0, 6000.0),
        (500.0, 8000.0),
        (650.0, 10000.0),
        (800.0, 12000.0),
    ]:
        ch1 += _gauss(t, pos, h, fwhm=6.0)
        ch2 += _gauss(t, pos, theta * h, fwhm=6.0)

    st = FileState()
    st.abif_raw = {
        "DATA1": ch1.tolist(),
        "DATA2": ch2.tolist(),
        "Dye#1": 2,
        "DyeN1": "FAM",
        "DyeN2": "JOE",
    }
    st.udatac = ["DATA1", "DATA2"]
    st.dyerange = range(2)
    st.Dye = ["blue", "green"]
    st.x_plot = list(range(1, length + 1))

    tab_w = main_window._create_tab_content(st)
    main_window.file_states.append(st)
    main_window.file_tab.addTab(tab_w, "primer_buffer.fsa")
    main_window.file_tab.setCurrentWidget(tab_w)

    panel_def = {
        "M_BLUE": {
            "dye": "blue",
            "min_size": 80.0,
            "max_size": 900.0,
            "stutter": [],
            "alleles": [
                {"label": "10", "size": 200.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
            ],
        },
        "M_GREEN": {
            "dye": "green",
            "min_size": 80.0,
            "max_size": 900.0,
            "stutter": [],
            "alleles": [
                {"label": "20", "size": 200.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
            ],
        },
    }
    st.panel_data = dict(st.panel_data or {})
    st.panel_data["_PrimerBufPanel"] = panel_def
    st.panel_combo.blockSignals(True)
    st.panel_combo.addItem("_PrimerBufPanel")
    st.panel_combo.setCurrentText("_PrimerBufPanel")
    st.panel_combo.blockSignals(False)

    _run_synthetic_pipeline(main_window, st, sized=True)

    green = {
        round(float(st.peakpositions[i]) / 10.0) * 10: i
        for i in range(len(st.peakchannels))
        if int(st.peakchannels[i]) == 2
    }
    # Primer-front peak at 30 bp (< 60 bp) is untouched.
    idx_primer = green[30]
    assert st.peakpullup[idx_primer] == "none"
    assert st.peakheights_corrected[idx_primer] == pytest.approx(
        float(st.peakheights[idx_primer]), abs=0.05
    )

    # Early-migration peak at 70 bp (inside safety buffer [60, 80)) is caught.
    idx_early = green[70]
    assert st.peakpullup[idx_early] == "pure"
    assert st.peakheights_corrected[idx_early] == 0.0


def test_flat_top_saturated_peaks_stay_off_scale_under_jbcd(main_window):
    """Flat-top clipped peaks at 32767 RFU on a sloped baseline stay flagged
    as saturated even when jBCD baseline correction is enabled, routing their
    pull-up into the off-scale branch (morphological hooks disabled)."""
    rng = np.random.default_rng(88)
    length = 1400
    t = np.arange(length, dtype=np.float64)
    # Sloped baseline in raw trace would tilt the flat top after jBCD.
    ch1 = 400.0 + 0.35 * t + rng.normal(0.0, 0.5, size=length)
    ch2 = 200.0 + 0.15 * t + rng.normal(0.0, 0.5, size=length)

    sat_specs = [
        (200.0, 42000.0),
        (400.0, 48000.0),
        (600.0, 54000.0),
        (800.0, 60000.0),
        (1000.0, 66000.0),
    ]
    for pos, h_true in sat_specs:
        ch1 += _gauss(t, pos, h_true, fwhm=7.0)
        # Off-scale pull-up with slightly widened flat-top response in ch2.
        ch2 += _gauss(t, pos, 0.03 * h_true, fwhm=9.5)
    # Clip raw ch1 at standard 16-bit ADC ceiling 32767.
    ch1 = np.minimum(ch1, 32767.0)

    st = FileState()
    st.abif_raw = {
        "DATA1": ch1.tolist(),
        "DATA2": ch2.tolist(),
        "Dye#1": 2,
        "DyeN1": "FAM",
        "DyeN2": "JOE",
    }
    st.udatac = ["DATA1", "DATA2"]
    st.dyerange = range(2)
    st.Dye = ["blue", "green"]
    st.x_plot = list(range(1, length + 1))

    tab_w = main_window._create_tab_content(st)
    main_window.file_states.append(st)
    main_window.file_tab.addTab(tab_w, "flat_top_jbcd.fsa")
    main_window.file_tab.setCurrentWidget(tab_w)
    st.do_BCD = True
    _attach_synthetic_panel(st, panel_name="_FlatTopPanel")
    _run_synthetic_pipeline(main_window, st, sized=True)

    blue_sat = [
        bool(st.peaksaturated[i])
        for i in range(len(st.peakchannels))
        if int(st.peakchannels[i]) == 1
    ]
    assert len(blue_sat) == 5
    assert all(blue_sat)

    green_idx = [
        i for i in range(len(st.peakchannels))
        if int(st.peakchannels[i]) == 2
    ]
    assert len(green_idx) == 5
    for idx in green_idx:
        assert st.peakpullup[idx] == "pure"
        assert st.peakpullup_shape[idx] is False
        assert st.peakalleles[idx] == ""


def test_uncertain_pullup_sets_spu_zero_and_preserves_measured_height(main_window):
    """Unconfirmed pull-up (< min_pairs coinciding peaks -> status 'uncertain')
    must set SPU=0, preserve allele calls, and keep measured height/area."""
    rng = np.random.default_rng(99)
    length = 800
    t = np.arange(length, dtype=np.float64)
    ch1 = rng.normal(0.0, 1.0, size=length)
    ch2 = rng.normal(0.0, 1.0, size=length)

    # Only 2 coinciding channel-1 -> channel-2 pairs (< min_pairs=4) -> 'uncertain'.
    for pos, h1, h2 in [(200.0, 6000.0, 300.0), (400.0, 8000.0, 400.0)]:
        ch1 += _gauss(t, pos, h1, fwhm=6.0)
        ch2 += _gauss(t, pos, h2, fwhm=6.0)

    st = FileState()
    st.abif_raw = {
        "DATA1": ch1.tolist(),
        "DATA2": ch2.tolist(),
        "Dye#1": 2,
        "DyeN1": "FAM",
        "DyeN2": "JOE",
    }
    st.udatac = ["DATA1", "DATA2"]
    st.dyerange = range(2)
    st.Dye = ["blue", "green"]
    st.x_plot = list(range(1, length + 1))

    tab_w = main_window._create_tab_content(st)
    main_window.file_states.append(st)
    main_window.file_tab.addTab(tab_w, "uncertain_spu.fsa")
    main_window.file_tab.setCurrentWidget(tab_w)

    panel_def = {
        "M_BLUE": {
            "dye": "blue",
            "min_size": 80.0,
            "max_size": 700.0,
            "stutter": [],
            "alleles": [
                {"label": "10", "size": 200.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "12", "size": 400.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
            ],
        },
        "M_GREEN": {
            "dye": "green",
            "min_size": 80.0,
            "max_size": 700.0,
            "stutter": [],
            "alleles": [
                {"label": "20", "size": 200.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
                {"label": "22", "size": 400.0, "left_bin": 2.0, "right_bin": 2.0, "virtual": False},
            ],
        },
    }
    st.panel_data = dict(st.panel_data or {})
    st.panel_data["_UncertainPanel"] = panel_def
    st.panel_combo.blockSignals(True)
    st.panel_combo.addItem("_UncertainPanel")
    st.panel_combo.setCurrentText("_UncertainPanel")
    st.panel_combo.blockSignals(False)

    _run_synthetic_pipeline(main_window, st, sized=True)

    green_idx = [
        i for i in range(len(st.peakchannels))
        if int(st.peakchannels[i]) == 2
    ]
    assert len(green_idx) == 2
    for idx in green_idx:
        assert st.peakpullup[idx] == "uncertain"
        assert st.peakspu[idx] == 0
        assert st.peakheights[idx] == pytest.approx(
            float(st.peakheights_raw[idx]), abs=0.01
        )
        assert st.peakalleles[idx].startswith("M_GREEN:")

    header, rows = main_window._build_csv_data(st)
    spu_col = header.index("SPU")
    for idx in green_idx:
        assert int(rows[idx][spu_col]) == 0
