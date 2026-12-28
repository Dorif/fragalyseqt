import os
import pytest
import numpy as np
from fragalyseqt.panelparser import (
    parse_genemapper, parse_genemarker, parse_osiris, load_panel,
    assign_alleles, has_bin_data, has_stutter_data,
)

PANELS_DIR = os.path.join(os.path.dirname(__file__), '..', 'docs', 'NIST_DATASET_PANELS')
TFS_DIR = os.path.join(PANELS_DIR, 'Thermo_Fisher_Scientific')
PPG_DIR = os.path.join(PANELS_DIR, 'Promega')
OSIRIS_DIR = os.path.join(os.path.dirname(__file__), '..', 'docs', 'OSIRIS_PANELS')

AMPFLSTR_PANELS = os.path.join(TFS_DIR, 'AmpFLSTR_Panels_v5X_Panels.txt')
AMPFLSTR_BINS = os.path.join(TFS_DIR, 'AmpFLSTR_Panels_v5X_AmpFLSTR_Bins_v5X_bins.txt')
AMPFLSTR_STUTTER = os.path.join(TFS_DIR, 'AmpFLSTR_Panels_v5X_stutter.txt')
PPF6C_PANELS = os.path.join(PPG_DIR, 'PowerPlex_Fusion_6C_Panels_IDX_v1.2_Panels.txt')
PPF6C_BINS = os.path.join(PPG_DIR, 'PowerPlex_Fusion_6C_Panels_IDX_v1.2_PowerPlex_Fusion_6C_Bins_IDX_v1.2_bins.txt')
PPY23_PANELS = os.path.join(PPG_DIR, 'PowerPlexY23_Panels_IDX_v1.2_Panels.txt')
PPY23_BINS = os.path.join(PPG_DIR, 'PowerPlexY23_Panels_IDX_v1.2_PowerPlexY23_Bins_IDX_v1.2_bins.txt')
PPY23_STUTTER = os.path.join(PPG_DIR, 'PowerPlexY23_Panels_IDX_v1.2_stutter.txt')
GLOBALFILER_XML = os.path.join(OSIRIS_DIR, 'GlobalFiler_LadderInfo.xml')


# ---------------------------------------------------------------------------
# GeneMapper — panels file only
# ---------------------------------------------------------------------------

def test_genemapper_panels_parses():
    panels = parse_genemapper(AMPFLSTR_PANELS)
    assert len(panels) > 0


def test_genemapper_panels_have_markers():
    panels = parse_genemapper(AMPFLSTR_PANELS)
    for panel in panels.values():
        assert len(panel) > 0, "Panel must have at least one marker"


def test_genemapper_panels_no_bin_data_without_bins_file():
    panels = parse_genemapper(AMPFLSTR_PANELS)
    assert not has_bin_data(panels), "No bin data expected without bins file"


def test_genemapper_panels_no_stutter_without_stutter_file():
    panels = parse_genemapper(AMPFLSTR_PANELS)
    assert not has_stutter_data(panels)


# ---------------------------------------------------------------------------
# GeneMapper — with bins
# ---------------------------------------------------------------------------

def test_genemapper_bins_loaded():
    panels = parse_genemapper(AMPFLSTR_PANELS, AMPFLSTR_BINS)
    assert has_bin_data(panels), "Bin data expected after loading bins file"


def test_genemapper_bins_sizes_are_floats():
    panels = parse_genemapper(AMPFLSTR_PANELS, AMPFLSTR_BINS)
    for panel in panels.values():
        for marker in panel.values():
            for allele in marker['alleles']:
                assert isinstance(allele['size'], float)
                assert isinstance(allele['left_bin'], float)
                assert isinstance(allele['right_bin'], float)


# ---------------------------------------------------------------------------
# GeneMapper — with stutter
# ---------------------------------------------------------------------------

def test_genemapper_stutter_loaded():
    panels = parse_genemapper(AMPFLSTR_PANELS, AMPFLSTR_BINS, AMPFLSTR_STUTTER)
    assert has_stutter_data(panels)


def test_genemapper_stutter_ratios_positive():
    panels = parse_genemapper(PPY23_PANELS, PPY23_BINS, PPY23_STUTTER)
    for panel in panels.values():
        for marker in panel.values():
            rules = marker['stutter']
            assert isinstance(rules, list)
            for rule in rules:
                assert rule['type'] in ('minus', 'plus')
                assert rule['ratio'] > 0, f"Stutter ratio must be > 0, got {rule['ratio']}"
                assert rule['min_bp'] <= rule['max_bp']


# ---------------------------------------------------------------------------
# OSIRIS
# ---------------------------------------------------------------------------

def test_osiris_parses():
    panels = parse_osiris(GLOBALFILER_XML)
    assert len(panels) > 0


def test_osiris_markers_have_min_max():
    panels = parse_osiris(GLOBALFILER_XML)
    for panel in panels.values():
        for marker in panel.values():
            assert marker['min_size'] is not None
            assert marker['max_size'] is not None
            assert marker['min_size'] < marker['max_size']


def test_osiris_default_bins_are_positive():
    panels = parse_osiris(GLOBALFILER_XML)
    for panel in panels.values():
        for marker in panel.values():
            for allele in marker['alleles']:
                assert allele['left_bin'] > 0
                assert allele['right_bin'] > 0


# ---------------------------------------------------------------------------
# assign_alleles
# ---------------------------------------------------------------------------

def _simple_panel():
    return {
        'D3S1358': {
            'dye': 'blue',
            'min_size': 100.0,
            'max_size': 160.0,
            'stutter': [],
            'alleles': [
                {'label': '14', 'size': 120.0, 'left_bin': 0.5, 'right_bin': 0.5, 'virtual': False},
                {'label': '15', 'size': 124.0, 'left_bin': 0.5, 'right_bin': 0.5, 'virtual': False},
                {'label': '16', 'size': 128.0, 'left_bin': 0.5, 'right_bin': 0.5, 'virtual': True},
            ]
        }
    }


def test_assign_alleles_match():
    result = assign_alleles([120.1, 124.3], [1, 1], _simple_panel())
    assert result[0] == 'D3S1358:14'
    assert result[1] == 'D3S1358:15'


def test_assign_alleles_virtual_no_suffix():
    panel = _simple_panel()
    assert panel['D3S1358']['alleles'][2]['virtual'] is True
    result = assign_alleles([128.0], [1], panel)
    assert result[0] == 'D3S1358:16'


def test_assign_alleles_outside_range():
    result = assign_alleles([80.0], [1], _simple_panel())
    assert result[0] == ''


def test_assign_alleles_in_range_no_bin_match():
    # In range but outside all bin windows → OL
    result = assign_alleles([115.0], [1], _simple_panel())
    assert result[0] == 'D3S1358:OL'


def test_assign_alleles_wrong_channel():
    # Channel 2 = green, panel expects blue (ch 1) → no match
    result = assign_alleles([120.0], [2], _simple_panel())
    assert result[0] == ''


def test_assign_alleles_no_bins():
    panel = {
        'D3S1358': {
            'dye': 'blue', 'min_size': 100.0, 'max_size': 160.0,
            'stutter': [],
            'alleles': [{'label': '14', 'size': None,
                         'left_bin': None, 'right_bin': None, 'virtual': False}]
        }
    }
    result = assign_alleles([120.0], [1], panel)
    assert result[0] == 'D3S1358:?'


def test_assign_alleles_empty():
    result = assign_alleles([], [], _simple_panel())
    assert result == []


# ---------------------------------------------------------------------------
# Multi-rule stutter, repeat_unit, companion guard, GeneMarker HID & load_panel
# ---------------------------------------------------------------------------

def test_genemapper_multiple_stutter_rules_preserved():
    panels = parse_genemapper(AMPFLSTR_PANELS, AMPFLSTR_BINS, AMPFLSTR_STUTTER)
    # DYS19 in Yfiler_Plus has 2 Plus rules (+2 bp, +4 bp) and 2 Minus rules (-2 bp, -4 bp)
    dys19 = None
    for panel in panels.values():
        if 'DYS19' in panel and len(panel['DYS19']['stutter']) >= 4:
            dys19 = panel['DYS19']
            break
    assert dys19 is not None, "Expected DYS19 with >=4 stutter rules in AmpFLSTR stutter file"
    rules = dys19['stutter']
    minus_rules = [r for r in rules if r['type'] == 'minus']
    plus_rules = [r for r in rules if r['type'] == 'plus']
    assert len(minus_rules) == 2
    assert len(plus_rules) == 2
    assert {(r['min_bp'], r['max_bp']) for r in minus_rules} == {(1.25, 2.75), (3.25, 4.75)}
    assert {(r['min_bp'], r['max_bp']) for r in plus_rules} == {(1.25, 2.75), (3.25, 4.75)}
    assert max(r['ratio'] for r in minus_rules) == pytest.approx(0.1268)
    assert max(r['ratio'] for r in plus_rules) == pytest.approx(0.0372)


def test_genemapper_fusion6c_style_multi_minus_and_zero_amel(tmp_path):
    panels_file = tmp_path / 'panels.txt'
    stutter_file = tmp_path / 'stutter.txt'
    panels_file.write_text(
        "Version\tGMID-X v 1.0\n"
        "Kit type:\tMICROSATELLITE\n"
        "Panel\tPPF6C_Test\tnull\n"
        "AMEL\tblue\t80\t89\tX,Y\t9\tnone\tX, Y\n"
        "D1S1656\tblue\t152\t209.5\t12,13\t4\tnone\t9, 10, 11\n"
        "D22S1045\tred\t430\t478\t16\t3\tnone\t7, 8, 9\n"
        "Penta E\tblue\t362\t482\t7,14\t5\tnone\t5, 6, 7\n",
        encoding='utf-8',
    )
    stutter_file.write_text(
        "Version\tSSFv1.0\n"
        "Chemistry Kit\tPPF6C_Test\n"
        "Panel Name\tPPF6C_Test\n"
        "Marker Name\tAMEL\n"
        "0\t3.25\t4.75\tMinus\n"
        "Marker Name\tD1S1656\n"
        "0.143\t3.25\t4.75\tMinus\n"
        "0.036\t1.25\t2.75\tMinus\n"
        "0.023\t3.25\t4.75\tPlus\n"
        "Marker Name\tD22S1045\n"
        "0.168\t2.25\t3.75\tMinus\n"
        "0.09\t2.25\t3.75\tPlus\n"
        "Marker Name\tPenta E\n"
        "0.072\t4.25\t5.75\tMinus\n"
        "0.019\t4.25\t5.75\tPlus\n"
        "Marker Name\tEXTRA_UNKNOWN_MARKER\n"
        "0.10\t3.25\t4.75\tMinus\n",
        encoding='utf-8',
    )
    panels = parse_genemapper(str(panels_file), '', str(stutter_file))
    p = panels['PPF6C_Test']
    assert 'EXTRA_UNKNOWN_MARKER' not in p
    assert p['AMEL']['repeat_unit'] == 9
    assert p['AMEL']['stutter'] == []
    assert p['D1S1656']['repeat_unit'] == 4
    assert p['D22S1045']['repeat_unit'] == 3
    assert p['Penta E']['repeat_unit'] == 5
    d1_rules = p['D1S1656']['stutter']
    assert len(d1_rules) == 3
    assert {(r['type'], r['ratio'], r['min_bp'], r['max_bp']) for r in d1_rules} == {
        ('minus', 0.143, 3.25, 4.75),
        ('minus', 0.036, 1.25, 2.75),
        ('plus', 0.023, 3.25, 4.75),
    }


def test_genemarker_decimal_stutter_virtual_enabled_and_rules(tmp_path):
    xml_file = tmp_path / 'gmhid.xml'
    xml_file.write_text(
        """<?xml version="1.0"?>
<Panel>
  <Vendor>GeneMarker</Vendor>
  <FileVersion>01.3a</FileVersion>
  <PanelName>PPF6C_GMHID_Test</PanelName>
  <Loci>
    <Locus>
      <MarkerTitle>D1S1656</MarkerTitle>
      <DyeIndex>1</DyeIndex>
      <n_NucleotideRepeats>4</n_NucleotideRepeats>
      <Enabled>1</Enabled>
      <LowerBoundary>153.7</LowerBoundary>
      <UpperBoundary>208.0</UpperBoundary>
      <LocusFilter StutterPer_N_L4='14' DecimalStutterPer_N_L4='3000'
                   StutterPer_N_L8='1'  DecimalStutterPer_N_L8='0'
                   StutterPer_N_R4='2'  DecimalStutterPer_N_R4='3000'
                   StutterPer_N_R2='1'  DecimalStutterPer_N_R2='0'
                   StutterPer_N_L2='3'  DecimalStutterPer_N_L2='6000' />
      <Allele Label='8' DefSize='154.33' Size='154.33' Left_Binning='0.50' Right_Binning='0.50' Control='0' />
      <Allele Label='9' DefSize='158.44' Size='158.44' Left_Binning='0.50' Right_Binning='0.50' Control='1' />
    </Locus>
    <Locus>
      <MarkerTitle>D22S1045</MarkerTitle>
      <DyeIndex>4</DyeIndex>
      <n_NucleotideRepeats>3</n_NucleotideRepeats>
      <Enabled>1</Enabled>
      <LowerBoundary>431.6</LowerBoundary>
      <UpperBoundary>475.4</UpperBoundary>
      <LocusFilter StutterPer_N_L4='16' DecimalStutterPer_N_L4='8000'
                   StutterPer_N_L8='1'  DecimalStutterPer_N_L8='0'
                   StutterPer_N_R4='9'  DecimalStutterPer_N_R4='0'
                   StutterPer_N_R2='0'  DecimalStutterPer_N_R2='0'
                   StutterPer_N_L2='0'  DecimalStutterPer_N_L2='0' />
      <Allele Label='16' DefSize='462.75' Size='462.75' Left_Binning='0.50' Right_Binning='0.50' Control='1' />
    </Locus>
    <Locus>
      <MarkerTitle>DYS391</MarkerTitle>
      <DyeIndex>6</DyeIndex>
      <n_NucleotideRepeats>4</n_NucleotideRepeats>
      <Enabled>1</Enabled>
      <LowerBoundary>80.9</LowerBoundary>
      <UpperBoundary>129.4</UpperBoundary>
      <LocusFilter StutterPer_N_L4='9' DecimalStutterPer_N_L4='4000'
                   StutterPer_N_R4='2' DecimalStutterPer_N_R4='0' />
      <Allele Label='10' DefSize='102.99' Size='102.99' Left_Binning='0.50' Right_Binning='0.50' Control='1' />
    </Locus>
    <Locus>
      <MarkerTitle>DISABLED_LOCUS</MarkerTitle>
      <DyeIndex>1</DyeIndex>
      <n_NucleotideRepeats>4</n_NucleotideRepeats>
      <Enabled>0</Enabled>
      <LowerBoundary>100.0</LowerBoundary>
      <UpperBoundary>120.0</UpperBoundary>
    </Locus>
  </Loci>
</Panel>
""",
        encoding='utf-8',
    )
    panels = parse_genemarker(str(xml_file))
    p = panels['PPF6C_GMHID_Test']
    assert 'DISABLED_LOCUS' not in p
    assert p['DYS391']['dye'] == 'purple'
    assert {(r['type'], r['ratio'], r['min_bp'], r['max_bp'])
            for r in p['DYS391']['stutter']} == {
        ('minus', 0.094, 3.25, 4.75),
        ('plus', 0.02, 3.25, 4.75),
    }

    d1 = p['D1S1656']
    assert d1['repeat_unit'] == 4
    assert {(r['type'], r['ratio'], r['min_bp'], r['max_bp'])
            for r in d1['stutter']} == {
        ('minus', 0.143, 3.25, 4.75),
        ('plus', 0.023, 3.25, 4.75),
        ('minus', 0.036, 1.25, 2.75),
        ('plus', 0.01, 1.25, 2.75),
        ('minus', 0.01, 7.25, 8.75),
    }
    by_label = {a['label']: a for a in d1['alleles']}
    assert by_label['8']['virtual'] is True
    assert by_label['9']['virtual'] is False

    d22 = p['D22S1045']
    assert d22['repeat_unit'] == 3
    assert {(r['type'], r['ratio'], r['min_bp'], r['max_bp'])
            for r in d22['stutter']} == {
        ('minus', 0.168, 2.25, 3.75),
        ('plus', 0.09, 2.25, 3.75),
        ('minus', 0.01, 5.25, 6.75),
    }

    assert 'PPF6C_GMHID_Test' in load_panel(str(xml_file))
    assert len(load_panel(GLOBALFILER_XML)) > 0


def test_panel_library_rejects_v1_schema_and_roundtrips_v2(tmp_path):
    import json
    from fragalyseqt.panelparser import load_panel_library, save_panel_library

    lib_path = tmp_path / 'panels.json'
    lib_path.write_text(
        json.dumps({'_version': 1, 'panels': {'OldPanel': {}}}),
        encoding='utf-8',
    )
    assert load_panel_library(str(lib_path)) == {}

    save_panel_library({'NewPanel': _simple_panel()}, str(lib_path))
    loaded = load_panel_library(str(lib_path))
    assert 'NewPanel' in loaded
    assert 'OldPanel' not in loaded

