import numpy as np
from fragalyseqt.stutterfilter import apply_stutter_filter


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _panel(rules, marker='D3S1358', min_size=90.0, max_size=160.0):
    return {
        marker: {
            'dye': 'blue',
            'min_size': min_size,
            'max_size': max_size,
            'stutter': rules,
            'alleles': [],
        }
    }


def _tetra_rules(minus=None, plus=None):
    rules = []
    if minus is not None:
        rules.append({'type': 'minus', 'ratio': minus, 'min_bp': 3.25, 'max_bp': 4.75})
    if plus is not None:
        rules.append({'type': 'plus', 'ratio': plus, 'min_bp': 3.25, 'max_bp': 4.75})
    return rules


# ---------------------------------------------------------------------------
# Core single-window behaviour
# ---------------------------------------------------------------------------

def test_stutter_marked_as_empty_string():
    # allele 13 at -4 bp has height 5% of allele 14 -> stutter (below 15%)
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 116.0]),
        peakheights=np.array([1000.0, 50.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=['D3S1358:14', 'D3S1358:13'],
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue'],
    )
    assert result[0] == 'D3S1358:14'
    assert result[1] == ''


def test_balanced_heterozygote_not_stutter():
    # Both alleles roughly equal in height -> neither is stutter
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 116.0]),
        peakheights=np.array([1000.0, 900.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=['D3S1358:14', 'D3S1358:13'],
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:14', 'D3S1358:13']


def test_no_stutter_data_skips_marker():
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 116.0]),
        peakheights=np.array([1000.0, 50.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=['D3S1358:14', 'D3S1358:13'],
        panel=_panel([]),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:14', 'D3S1358:13']


def test_zero_stutter_threshold_filters_nothing():
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 116.0]),
        peakheights=np.array([1000.0, 1.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=['D3S1358:14', 'D3S1358:13'],
        panel=_panel(_tetra_rules(minus=0.0)),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:14', 'D3S1358:13']


def test_plus_stutter():
    # allele 15 at +4 bp has height 2% of allele 14 -> n+1 stutter (below 5%)
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 124.0]),
        peakheights=np.array([1000.0, 20.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=['D3S1358:14', 'D3S1358:15'],
        panel=_panel(_tetra_rules(plus=0.05)),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:14', '']


def test_ils_not_touched():
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 116.0, 200.0]),
        peakheights=np.array([1000.0, 50.0, 5000.0]),
        peakchannels=np.array([1, 1, 5]),
        peakalleles=['D3S1358:14', 'D3S1358:13', 'ILS'],
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue', 'green', 'yellow', 'red', 'orange'],
    )
    assert result[2] == 'ILS'


def test_ol_stutter_inside_window_below_threshold_is_suppressed():
    # OL peak at -4.2 bp (within 3.25..4.75 bp) with height 6% < 15% -> suppressed
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 115.8, 116.0]),
        peakheights=np.array([1000.0, 60.0, 80.0]),
        peakchannels=np.array([1, 1, 1]),
        peakalleles=['D3S1358:14', 'D3S1358:OL', 'D3S1358:13'],
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:14', '', '']


def test_ol_stutter_inside_window_above_threshold_is_kept():
    result = apply_stutter_filter(
        peaksizes=np.array([120.0, 115.8, 116.0]),
        peakheights=np.array([1000.0, 300.0, 80.0]),
        peakchannels=np.array([1, 1, 1]),
        peakalleles=['D3S1358:14', 'D3S1358:OL', 'D3S1358:13'],
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:14', 'D3S1358:OL', '']


def test_input_not_mutated():
    alleles = ['D3S1358:14', 'D3S1358:13']
    apply_stutter_filter(
        peaksizes=np.array([120.0, 116.0]),
        peakheights=np.array([1000.0, 50.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=alleles,
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue'],
    )
    assert alleles == ['D3S1358:14', 'D3S1358:13']


# ---------------------------------------------------------------------------
# Multi-rule bp-window stutter filtering
# ---------------------------------------------------------------------------

def test_multi_rule_minus_4bp_minus_2bp_and_plus_4bp():
    rules = [
        {'type': 'minus', 'ratio': 0.143, 'min_bp': 3.25, 'max_bp': 4.75},
        {'type': 'minus', 'ratio': 0.036, 'min_bp': 1.25, 'max_bp': 2.75},
        {'type': 'plus',  'ratio': 0.023, 'min_bp': 3.25, 'max_bp': 4.75},
    ]
    result = apply_stutter_filter(
        peaksizes=np.array([183.00, 185.06, 187.06, 191.13]),
        peakheights=np.array([200.0, 50.0, 2000.0, 30.0]),
        peakchannels=np.array([1, 1, 1, 1]),
        peakalleles=['D1S1656:15', 'D1S1656:OL', 'D1S1656:16', 'D1S1656:17'],
        panel=_panel(rules, marker='D1S1656', min_size=150.0, max_size=215.0),
        dye_names=['blue'],
    )
    assert result == ['', '', 'D1S1656:16', '']


def test_multi_rule_uses_per_window_threshold_not_max():
    # Peak at -2 bp has ratio 5% — below -4 bp threshold (14.3%),
    # but ABOVE -2 bp threshold (3.6%), so it must NOT be suppressed.
    rules = [
        {'type': 'minus', 'ratio': 0.143, 'min_bp': 3.25, 'max_bp': 4.75},
        {'type': 'minus', 'ratio': 0.036, 'min_bp': 1.25, 'max_bp': 2.75},
    ]
    result = apply_stutter_filter(
        peaksizes=np.array([185.06, 187.06]),
        peakheights=np.array([100.0, 2000.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=['D1S1656:15.2', 'D1S1656:16'],
        panel=_panel(rules, marker='D1S1656', min_size=150.0, max_size=215.0),
        dye_names=['blue'],
    )
    assert result == ['D1S1656:15.2', 'D1S1656:16']


def test_multi_rule_multiple_plus_stutters():
    # DYS19 style: two Plus rules (+2 bp and +4 bp)
    rules = [
        {'type': 'plus', 'ratio': 0.0342, 'min_bp': 1.25, 'max_bp': 2.75},
        {'type': 'plus', 'ratio': 0.0372, 'min_bp': 3.25, 'max_bp': 4.75},
    ]
    result = apply_stutter_filter(
        peaksizes=np.array([190.0, 192.0, 194.0, 198.0]),
        peakheights=np.array([2000.0, 50.0, 60.0, 50.0]),
        peakchannels=np.array([1, 1, 1, 1]),
        peakalleles=['DYS19:14', 'DYS19:OL', 'DYS19:15', 'DYS19:16'],
        panel=_panel(rules, marker='DYS19', min_size=170.0, max_size=220.0),
        dye_names=['blue'],
    )
    # +2 bp (2.5% < 3.42%) and +4 bp (3.0% < 3.72%) suppressed; +8 bp kept
    assert result == ['DYS19:14', '', '', 'DYS19:16']


def test_multi_rule_ol_outside_window_not_suppressed():
    rules = [
        {'type': 'minus', 'ratio': 0.143, 'min_bp': 3.25, 'max_bp': 4.75},
        {'type': 'minus', 'ratio': 0.036, 'min_bp': 1.25, 'max_bp': 2.75},
    ]
    result = apply_stutter_filter(
        peaksizes=np.array([177.0, 183.0, 187.0]),
        peakheights=np.array([50.0, 100.0, 2000.0]),
        peakchannels=np.array([1, 1, 1]),
        peakalleles=['D1S1656:OL', 'D1S1656:OL', 'D1S1656:16'],
        panel=_panel(rules, marker='D1S1656', min_size=150.0, max_size=215.0),
        dye_names=['blue'],
    )
    # -10 bp OL is outside all stutter windows -> kept; -4 bp OL is inside -> suppressed
    assert result == ['D1S1656:OL', '', 'D1S1656:16']


def test_multi_rule_suppressed_stutter_does_not_cascade():
    rules = [
        {'type': 'minus', 'ratio': 0.15, 'min_bp': 3.25, 'max_bp': 4.75},
    ]
    result = apply_stutter_filter(
        peaksizes=np.array([116.0, 120.0, 124.0]),
        peakheights=np.array([20.0, 200.0, 2000.0]),
        peakchannels=np.array([1, 1, 1]),
        peakalleles=['D3S1358:13', 'D3S1358:14', 'D3S1358:15'],
        panel=_panel(rules),
        dye_names=['blue'],
    )
    # 14 suppressed by 15; 13 is 8 bp below 15 and must not be cascade-suppressed by 14
    assert result == ['D3S1358:13', '', 'D3S1358:15']


def test_empty_rules_skips_amel_marker():
    result = apply_stutter_filter(
        peaksizes=np.array([81.5, 87.68]),
        peakheights=np.array([1000.0, 50.0]),
        peakchannels=np.array([1, 1]),
        peakalleles=['AMEL:X', 'AMEL:Y'],
        panel=_panel([], marker='AMEL', min_size=80.0, max_size=89.0),
        dye_names=['blue'],
    )
    assert result == ['AMEL:X', 'AMEL:Y']


# ---------------------------------------------------------------------------
# MARKER:OL peaks as stutter parents
# ---------------------------------------------------------------------------


def test_ol_parent_suppresses_ol_stutter():
    # Shifted allele / microvariant labelled MARKER:OL acts as stutter parent
    # for both minus and plus OL stutters within bp windows.
    result = apply_stutter_filter(
        peaksizes=np.array([116.6, 120.6, 124.6, 130.6]),
        peakheights=np.array([100.0, 2000.0, 40.0, 50.0]),
        peakchannels=np.array([1, 1, 1, 1]),
        peakalleles=['D3S1358:OL', 'D3S1358:OL', 'D3S1358:OL', 'D3S1358:OL'],
        panel=_panel(_tetra_rules(minus=0.15, plus=0.05)),
        dye_names=['blue'],
    )
    # -4 bp (5% < 15%) & +4 bp (2% < 5%) suppressed; +10 bp kept
    assert result == ['', 'D3S1358:OL', '', 'D3S1358:OL']


def test_ol_parent_suppresses_binned_stutter_but_keeps_true_allele():
    # Tall OL allele suppresses a small binned peak in its -4 bp window,
    # while leaving a balanced heterozygote binned allele untouched.
    result = apply_stutter_filter(
        peaksizes=np.array([116.2, 120.6, 124.6]),
        peakheights=np.array([100.0, 2000.0, 1800.0]),
        peakchannels=np.array([1, 1, 1]),
        peakalleles=['D3S1358:13', 'D3S1358:OL', 'D3S1358:15'],
        panel=_panel(_tetra_rules(minus=0.15, plus=0.05)),
        dye_names=['blue'],
    )
    assert result == ['', 'D3S1358:OL', 'D3S1358:15']


def test_suppressed_ol_stutter_does_not_cascade():
    # 15 suppresses OL stutter at -3.8 bp; the suppressed OL must not
    # cascade-suppress a smaller peak at -4 bp below it.
    result = apply_stutter_filter(
        peaksizes=np.array([116.2, 120.2, 124.0]),
        peakheights=np.array([20.0, 200.0, 2000.0]),
        peakchannels=np.array([1, 1, 1]),
        peakalleles=['D3S1358:OL', 'D3S1358:OL', 'D3S1358:15'],
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:OL', '', 'D3S1358:15']


def test_bare_ol_and_other_marker_ol_are_ignored():
    # Bare 'OL' (without marker prefix) and another marker's ':OL' must neither
    # act as parents nor be suppressed for D3S1358.
    result = apply_stutter_filter(
        peaksizes=np.array([116.0, 120.0, 124.0]),
        peakheights=np.array([50.0, 2000.0, 2000.0]),
        peakchannels=np.array([1, 1, 1]),
        peakalleles=['D3S1358:13', 'OL', 'vWA:OL'],
        panel=_panel(_tetra_rules(minus=0.15)),
        dye_names=['blue'],
    )
    assert result == ['D3S1358:13', 'OL', 'vWA:OL']
