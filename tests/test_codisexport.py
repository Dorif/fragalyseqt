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

import os
from types import SimpleNamespace

import pytest

from fragalyseqt.codisexport import (
    DDEM_CATEGORY_ITEMS,
    DDEM_KITS,
    DDEM_LOCI_09,
    DDEM_SPECIMEN_CATEGORIES,
    EXPORT_FORMATS,
    FORMAT_CMF_32,
    FORMAT_DDEM_09,
    FORMAT_RAPID,
    build_ddem_xml,
    extract_loci,
    normalize_ddem_kit,
    valid_loci_for,
)
from fragalyseqt.localize import localizefq
from fragalyseqt.refprofile import profiles_from_codis_xml
from fragalyseqt.safexml import fromstring as xml_fromstring

_DDEM_NS = "urn:NDNADImportFile-schema"


def _tag(name):
    return f"{{{_DDEM_NS}}}{name}"


def _sample_rows():
    return [
        {
            "specimen_id": "SAMPLE_88291",
            "category": "嫌疑人",
            "comment": "Reference blood standard",
            "case_id": "CASE_2026_0981",
            "source_id": "Yes",
            "partial": False,
            "loci": {
                "Amelogenin": ["X", "Y"],
                "D8S1179": ["12", "14"],
                "D22S1045": ["15", "16"],
                "D2S441": ["10", "11.3"],
            },
        }
    ]


def test_ddem_constants_and_format_registry():
    assert FORMAT_DDEM_09 in EXPORT_FORMATS
    assert valid_loci_for(FORMAT_DDEM_09) == DDEM_LOCI_09
    assert len(DDEM_LOCI_09) == 21
    assert len(DDEM_SPECIMEN_CATEGORIES) == 22
    assert len(DDEM_CATEGORY_ITEMS) == 22
    assert len(DDEM_KITS) == 15
    # Verify domestic kit whitespace padding is preserved verbatim.
    for padded in (
        " ACGU 17+1",
        " GoldenEye 16A ",
        " DNATyper 15 Plus ",
        " GoldenEye 16BT",
        " GoldenEye 16C",
        " GoldenEye 20A ",
    ):
        assert padded in DDEM_KITS


def test_normalize_ddem_kit_preserves_padding_and_rejects_unknown():
    assert normalize_ddem_kit("") == ""
    assert normalize_ddem_kit("   ") == ""
    assert normalize_ddem_kit("Identifiler") == "Identifiler"
    assert normalize_ddem_kit("GoldenEye 20A") == " GoldenEye 20A "
    assert normalize_ddem_kit("goldeneye 16a") == " GoldenEye 16A "
    assert normalize_ddem_kit("ACGU 17+1") == " ACGU 17+1"
    with pytest.raises(ValueError, match="Unsupported DDEM 0.9 kit"):
        normalize_ddem_kit("PowerPlex Fusion 6C")


def test_extract_loci_filters_to_ddem_09_set():
    state = SimpleNamespace(
        peaksizes=[100.0] * 10,
        peakheights=[500.0] * 10,
        peakalleles=[
            "AMEL:X",
            "AMEL:Y",
            "THO1:9.3",
            "TP0X:8",
            "D22S1045:15",
            "D2S441:11",
            "D1S1656:16",
            "D12S391:18",
            "D6S1043:12",
            "DYS391:10",
        ],
    )
    loci = extract_loci(state, DDEM_LOCI_09)
    assert set(loci.keys()) == {"AMEL", "TH01", "TPOX", "D22S1045", "D2S441"}
    assert loci["AMEL"] == ["X", "Y"]
    assert loci["TH01"] == ["9.3"]


def test_extract_loci_strips_virtual_asterisk_and_skips_ol_question():
    state = SimpleNamespace(
        peaksizes=[100.0] * 6,
        peakheights=[500.0, 600.0, 550.0, 400.0, 300.0, 450.0],
        peakalleles=[
            "D3S1358:14*",
            "D3S1358:15",
            "AMEL:X*",
            "vWA:OL",
            "FGA:?",
            "D3S1358:14",
        ],
    )
    loci = extract_loci(state)
    assert loci == {
        "D3S1358": ["14", "15"],
        "AMEL": ["X"],
    }


def test_build_ddem_xml_structure_sequence_and_attributes():
    xml_str = build_ddem_xml(
        _sample_rows(),
        dest_lab="LAB_NAT01",
        source_lab="LAB_PROV08",
        submit_user="operator_01",
        submit_dt="2026-11-25T14:30:00",
        batch_id="PLATE_20261125_STR",
        kit="GoldenEye 20A",
    )
    root = xml_fromstring(xml_str)
    assert root.tag == _tag("NDNADImportFile")

    # Verify exact sequence of header children + SPECIMEN.
    child_tags = [el.tag for el in list(root)]
    assert child_tags == [
        _tag("HEADERVERSION"),
        _tag("MESSAGETYPE"),
        _tag("DESTINATIONLAB"),
        _tag("SOURCELAB"),
        _tag("SUBMITBYUSERID"),
        _tag("SUBMITDATETIME"),
        _tag("BATCHID"),
        _tag("KIT"),
        _tag("SPECIMEN"),
    ]
    assert root.findtext(_tag("HEADERVERSION")) == "0.9"
    assert root.findtext(_tag("MESSAGETYPE")) == "Import"
    assert root.findtext(_tag("DESTINATIONLAB")) == "LAB_NAT01"
    assert root.findtext(_tag("SOURCELAB")) == "LAB_PROV08"
    assert root.findtext(_tag("SUBMITBYUSERID")) == "operator_01"
    assert root.findtext(_tag("SUBMITDATETIME")) == "2026-11-25T14:30:00"
    assert root.findtext(_tag("BATCHID")) == "PLATE_20261125_STR"
    # Padded kit literal preserved verbatim in both header and LOCUS attribute.
    assert root.findtext(_tag("KIT")) == " GoldenEye 20A "

    spec = root.find(_tag("SPECIMEN"))
    assert spec.attrib == {
        "CASEID": "CASE_2026_0981",
        "SOURCEID": "Yes",
        "PARTIAL": "false",
    }
    spec_children = [el.tag for el in list(spec)]
    assert spec_children[:3] == [
        _tag("SPECIMENID"),
        _tag("SPECIMENCATEGORY"),
        _tag("SPECIMENCOMMENT"),
    ]
    assert spec.findtext(_tag("SPECIMENID")) == "SAMPLE_88291"
    assert spec.findtext(_tag("SPECIMENCATEGORY")) == "嫌疑人"
    assert spec.findtext(_tag("SPECIMENCOMMENT")) == "Reference blood standard"

    loci = spec.findall(_tag("LOCUS"))
    assert len(loci) == 4
    first_locus = loci[0]
    assert first_locus.attrib == {
        "BATCHID": "PLATE_20261125_STR",
        "KIT": " GoldenEye 20A ",
    }
    assert [el.tag for el in list(first_locus)[:3]] == [
        _tag("LOCUSNAME"),
        _tag("READINGBY"),
        _tag("READINGDATETIME"),
    ]
    alleles = first_locus.findall(_tag("ALLELE"))
    assert len(alleles) == 2
    assert all(a.get("ALLELEREQUIRED") == "false" for a in alleles)
    assert [a.findtext(_tag("ALLELEVALUE")) for a in alleles] == ["X", "Y"]


def test_build_ddem_xml_allele_required_and_per_locus_overrides():
    rows = [
        {
            "specimen_id": "SPEC_REQ",
            "category": "混合样本",
            "partial": True,
            "loci": [
                {
                    "name": "D8S1179",
                    "batch_id": "LOC_BATCH_1",
                    "kit": "Identifiler",
                    "reading_by": "reviewer_02",
                    "reading_dt": "2026-11-25T15:00:00",
                    "alleles": [
                        ("12", True),
                        {"value": "14", "required": False},
                    ],
                }
            ],
        }
    ]
    xml_str = build_ddem_xml(
        rows,
        dest_lab="LAB01",
        source_lab="LAB02",
        submit_user="op1",
        submit_dt="2026-11-25T14:30:00",
    )
    root = xml_fromstring(xml_str)
    # Optional header BATCHID and KIT omitted when empty.
    assert root.find(_tag("BATCHID")) is None
    assert root.find(_tag("KIT")) is None
    spec = root.find(_tag("SPECIMEN"))
    assert spec.get("PARTIAL") == "true"
    loc = spec.find(_tag("LOCUS"))
    assert loc.get("BATCHID") == "LOC_BATCH_1"
    assert loc.get("KIT") == "Identifiler"
    assert loc.findtext(_tag("READINGBY")) == "reviewer_02"
    assert loc.findtext(_tag("READINGDATETIME")) == "2026-11-25T15:00:00"
    alleles = loc.findall(_tag("ALLELE"))
    assert [a.get("ALLELEREQUIRED") for a in alleles] == ["true", "false"]


@pytest.mark.parametrize(
    "kwargs, match",
    [
        ({"dest_lab": ""}, "DESTINATIONLAB"),
        ({"dest_lab": "X" * 11}, "DESTINATIONLAB"),
        ({"source_lab": "Y" * 11}, "SOURCELAB"),
        ({"submit_user": "U" * 21}, "SUBMITBYUSERID"),
        ({"submit_dt": "2026-11-25 14:30:00"}, "ISO-8601"),
        ({"submit_dt": "1900-01-01T00:00:00"}, "between 1900-01-01"),
        ({"submit_dt": "2079-06-06T00:00:00"}, "between 1900-01-01"),
        ({"batch_id": "B" * 33}, "BATCHID"),
        ({"kit": "UnknownKit"}, "Unsupported DDEM 0.9 kit"),
        ({"rows": []}, "at least one specimen"),
    ],
)
def test_build_ddem_xml_header_validation(kwargs, match):
    params = dict(
        rows=_sample_rows(),
        dest_lab="LAB01",
        source_lab="LAB02",
        submit_user="op1",
        submit_dt="2026-11-25T14:30:00",
    )
    params.update(kwargs)
    with pytest.raises(ValueError, match=match):
        build_ddem_xml(**params)


def test_build_ddem_xml_uniqueness_and_specimen_validation():
    base = dict(
        dest_lab="LAB01",
        source_lab="LAB02",
        submit_user="op1",
        submit_dt="2026-11-25T14:30:00",
    )
    # Duplicate SPECIMENID (UNIQUE_SPEC)
    dup_spec = _sample_rows() + _sample_rows()
    with pytest.raises(ValueError, match="Duplicate SPECIMENID"):
        build_ddem_xml(dup_spec, **base)

    # Invalid category
    bad_cat = _sample_rows()
    bad_cat[0]["category"] = "Forensic, Unknown"
    with pytest.raises(ValueError, match="SPECIMENCATEGORY"):
        build_ddem_xml(bad_cat, **base)

    # Invalid SOURCEID
    bad_src = _sample_rows()
    bad_src[0]["source_id"] = "Maybe"
    with pytest.raises(ValueError, match="SOURCEID"):
        build_ddem_xml(bad_src, **base)

    # Duplicate LOCUSNAME (UNIQUE_LOCI)
    dup_loc = _sample_rows()
    dup_loc[0]["loci"] = [
        {"name": "D8S1179", "alleles": ["12"]},
        {"name": "D8S1179", "alleles": ["13"]},
    ]
    with pytest.raises(ValueError, match="Duplicate LOCUSNAME"):
        build_ddem_xml(dup_loc, **base)

    # Both AMEL and Amelogenin in one specimen
    both_amel = _sample_rows()
    both_amel[0]["loci"] = {
        "AMEL": ["X", "Y"],
        "Amelogenin": ["X", "Y"],
    }
    with pytest.raises(ValueError, match="both AMEL and Amelogenin"):
        build_ddem_xml(both_amel, **base)

    # Invalid locus name
    bad_loc = _sample_rows()
    bad_loc[0]["loci"] = {"D6S1043": ["11", "12"]}
    with pytest.raises(ValueError, match="LOCUSNAME"):
        build_ddem_xml(bad_loc, **base)

    # Too many alleles (>8)
    many_alleles = _sample_rows()
    many_alleles[0]["loci"] = {"FGA": [str(i) for i in range(18, 27)]}
    with pytest.raises(ValueError, match="between 1 and 8 alleles"):
        build_ddem_xml(many_alleles, **base)


def test_ddem_xml_roundtrip_into_refprofiles(tmp_path):
    xml_str = build_ddem_xml(
        _sample_rows(),
        dest_lab="LAB_NAT01",
        source_lab="LAB_PROV08",
        submit_user="operator_01",
        submit_dt="2026-11-25T14:30:00",
        batch_id="BATCH_1",
        kit="Identifiler",
    )
    path = tmp_path / "ddem_sample.xml"
    path.write_text(xml_str, encoding="utf-8")

    profiles = profiles_from_codis_xml(str(path))
    assert len(profiles) == 1
    p = profiles[0]
    assert p.name == "SAMPLE_88291"
    assert p.role == "嫌疑人"
    assert p.notes == "Case ID: CASE_2026_0981; Reference blood standard"
    by_marker = {c.marker: (c.allele1, c.allele2) for c in p.calls}
    assert by_marker == {
        "Amelogenin": ("X", "Y"),
        "D8S1179": ("12", "14"),
        "D22S1045": ("15", "16"),
        "D2S441": ("10", "11.3"),
    }


@pytest.mark.parametrize(
    "lang",
    [
        "en_US.UTF-8",
        "ru_RU.UTF-8",
        "uk_UA.UTF-8",
        "ro_RO.UTF-8",
        "fr_FR.UTF-8",
        "bg_BG.UTF-8",
        "de_DE.UTF-8",
        "zh_CN.UTF-8",
    ],
)
def test_ddem_localization_keys_present_in_all_languages(lang, monkeypatch):
    monkeypatch.setattr("os.name", "posix")
    monkeypatch.setenv("LANG", lang)
    msg = {}
    localizefq(msg)
    for key in (
        "ddemdestlab",
        "ddemcaseid",
        "ddemsourceid",
        "ddempartial",
        "ddemsave",
        "ddemvalidation",
        "ddemdupid",
    ):
        assert key in msg and msg[key], f"{key} missing for {lang}"


# ── GUI dialog tests ─────────────────────────────────────────────────────────

def _make_state(alleles):
    return SimpleNamespace(
        panel_data={"dummy": {}},
        peaksizes=[100.0] * len(alleles),
        peakheights=[1000.0] * len(alleles),
        peakalleles=list(alleles),
    )


def test_codis_export_dialog_ddem_mode_and_build(qapp, monkeypatch):
    pytest.importorskip("pyqtgraph")
    from fragalyseqt import codisexport as ce

    msg = {}
    monkeypatch.setattr("os.name", "posix")
    monkeypatch.setenv("LANG", "en_US.UTF-8")
    localizefq(msg)

    s1 = _make_state(["D8S1179:12", "D8S1179:14", "D22S1045:15", "D6S1043:11"])
    s2 = _make_state(["vWA:17", "vWA:18", "AMEL:X", "AMEL:Y"])
    dlg = ce.CODISExportDialog([s1, s2], ["sample_a.fsa", "sample_b.fsa"], msg)

    # Default CMF 3.2: DDEM columns hidden, standard kit input visible.
    assert dlg._format.currentText() == FORMAT_CMF_32
    assert dlg._kit.isHidden() is False
    assert dlg._ddem_kit.isHidden() is True
    assert dlg._table.isColumnHidden(dlg._COL_CASEID) is True

    # Switch to DDEM 0.9.
    dlg._format.setCurrentText(FORMAT_DDEM_09)
    assert dlg._kit.isHidden() is True
    assert dlg._ddem_kit.isHidden() is False
    assert dlg._rapid_box.isHidden() is True
    assert dlg._table.isColumnHidden(dlg._COL_UNIQUE) is True
    assert dlg._table.isColumnHidden(dlg._COL_CASEID) is False
    assert dlg._table.isColumnHidden(dlg._COL_SOURCEID) is False
    assert dlg._table.isColumnHidden(dlg._COL_PARTIAL) is False
    assert dlg._dest_ori_lbl.text() == msg["ddemdestlab"]
    assert dlg._cat_combos[0].count() == 22
    assert dlg._cat_combos[0].currentData() == "未知样本"

    # Fill header and per-specimen DDEM fields.
    dlg._dest_ori.setText("LAB_NAT01")
    dlg._source_lab.setText("LAB_PROV08")
    dlg._submit_user.setText("analyst_01")
    dlg._batch_id.setText("BATCH_01")
    idx_kit = dlg._ddem_kit.findData(" GoldenEye 20A ")
    assert idx_kit >= 0
    dlg._ddem_kit.setCurrentIndex(idx_kit)

    idx_suspect = dlg._cat_combos[0].findData("嫌疑人")
    dlg._cat_combos[0].setCurrentIndex(idx_suspect)
    dlg._table.item(0, dlg._COL_CASEID).setText("CASE_42")
    dlg._source_id_combos[0].setCurrentText("Yes")
    dlg._table.item(0, dlg._COL_PARTIAL).setCheckState(dlg._checked_state())

    xml_str = dlg._build_ddem()
    assert xml_str is not None
    root = xml_fromstring(xml_str)
    assert root.tag == _tag("NDNADImportFile")
    assert root.findtext(_tag("KIT")) == " GoldenEye 20A "

    specs = root.findall(_tag("SPECIMEN"))
    assert len(specs) == 2
    assert specs[0].get("CASEID") == "CASE_42"
    assert specs[0].get("SOURCEID") == "Yes"
    assert specs[0].get("PARTIAL") == "true"
    assert specs[0].findtext(_tag("SPECIMENCATEGORY")) == "嫌疑人"
    loc_names_0 = [el.findtext(_tag("LOCUSNAME"))
                   for el in specs[0].findall(_tag("LOCUS"))]
    # D6S1043 is outside DDEM_LOCI_09 and must be excluded.
    assert set(loc_names_0) == {"D8S1179", "D22S1045"}

    # Duplicate specimen IDs must be rejected with a warning.
    warnings = []
    monkeypatch.setattr(
        ce, "msgbox", lambda h, m, t: warnings.append((h, m, t)))
    dlg._table.item(1, 2).setText("sample_a")
    assert dlg._build_ddem() is None
    assert len(warnings) == 1
    assert "sample_a" in warnings[0][1]

    # Switching to Rapid Import CMF restores Rapid columns and hides DDEM ones.
    dlg._format.setCurrentText(FORMAT_RAPID)
    assert dlg._kit.isHidden() is False
    assert dlg._ddem_kit.isHidden() is True
    assert dlg._table.isColumnHidden(dlg._COL_UNIQUE) is False
    assert dlg._table.isColumnHidden(dlg._COL_CASEID) is True
    dlg.close()
