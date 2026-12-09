import os
import tempfile

import pytest

from fragalyseqt.analysisprofiles import (
    DEFAULT_ANALYSIS_PARAMS,
    DEFAULT_PROFILE_NAME,
    AnalysisProfileConflict,
    normalize_analysis_params,
    params_from_row,
    save_analysis_profile,
)
from fragalyseqt.database import SQLiteBackend


@pytest.fixture
def db():
    with tempfile.NamedTemporaryFile(suffix='.db', delete=False) as f:
        path = f.name
    backend = SQLiteBackend(path)
    yield backend
    backend.close()
    os.unlink(path)


def test_default_params_are_complete_and_valid():
    params = normalize_analysis_params({})
    assert params == DEFAULT_ANALYSIS_PARAMS
    assert params['size_standard'] == 'GS600LIZ'
    assert params['sizing_method'] == 'Local Southern'
    assert params['size_call'] is False


def test_partial_params_are_merged_with_defaults():
    params = normalize_analysis_params({'min_height': 250,
                                        'baseline_correction': 'true'})
    assert params['min_height'] == 250
    assert params['baseline_correction'] is True
    assert params['min_width'] == DEFAULT_ANALYSIS_PARAMS['min_width']


def test_invalid_params_are_rejected():
    with pytest.raises(ValueError):
        normalize_analysis_params({'min_height': 0})
    with pytest.raises(ValueError):
        normalize_analysis_params({'unknown_setting': 1})
    with pytest.raises(ValueError):
        normalize_analysis_params({'size_standard': ''})


def test_save_and_read_profile(db):
    result = save_analysis_profile(
        db, '  MLPA routine  ', {'min_height': 300}, 'tester')
    assert result['status'] == 'saved'
    assert result['name'] == 'MLPA routine'
    assert result['overwritten'] is False
    row = db.get_analysis_profile(result['profile_id'])
    assert row['name'] == 'MLPA routine'
    assert params_from_row(row)['min_height'] == 300
    assert params_from_row(row)['min_width'] == 4
    assert [p['name'] for p in db.get_analysis_profile_list()] == [
        'MLPA routine']


def test_duplicate_name_requires_explicit_resolution(db):
    first = save_analysis_profile(db, 'Routine', {}, 'tester')
    with pytest.raises(AnalysisProfileConflict) as exc:
        save_analysis_profile(db, 'routine', {'min_height': 500}, 'tester')
    assert exc.value.profile_id == first['profile_id']
    assert len(db.get_analysis_profile_list()) == 1
    first_row = db.get_analysis_profile(first['profile_id'])
    assert first_row['supersedes_id'] is None


def test_rename_creates_distinct_profile_without_superseding(db):
    first = save_analysis_profile(db, 'Routine', {}, 'tester')
    renamed = save_analysis_profile(
        db, 'Routine', {'min_height': 500}, 'tester', new_name='Routine v2')
    assert renamed['name'] == 'Routine v2'
    assert renamed['supersedes_id'] is None
    assert renamed['overwritten'] is False
    assert {p['name'] for p in db.get_analysis_profile_list()} == {
        'Routine', 'Routine v2'}
    assert params_from_row(
        db.get_analysis_profile(first['profile_id']))['min_height'] == 75


def test_overwrite_appends_version_and_hides_old_current_row(db):
    first = save_analysis_profile(db, 'Routine', {'min_height': 100}, 'tester')
    second = save_analysis_profile(
        db, 'ROUTINE', {'min_height': 900}, 'tester', overwrite=True)
    assert second['supersedes_id'] == first['profile_id']
    assert second['overwritten'] is True
    current = db.get_analysis_profile_list()
    assert len(current) == 1
    assert current[0]['id'] == second['profile_id']
    assert current[0]['name'] == 'ROUTINE'
    old = db.get_analysis_profile(first['profile_id'])
    assert params_from_row(old)['min_height'] == 100
    assert params_from_row(
        db.get_analysis_profile(second['profile_id']))['min_height'] == 900


def test_default_profile_name_is_reserved_case_insensitively(db):
    with pytest.raises(ValueError):
        save_analysis_profile(db, DEFAULT_PROFILE_NAME.lower(), {}, 'tester')


def test_failed_rename_leaves_no_partial_row(db):
    save_analysis_profile(db, 'Routine', {}, 'tester')
    with pytest.raises(AnalysisProfileConflict):
        save_analysis_profile(db, 'Other', {}, 'tester', new_name='routine')
    assert len(db.get_analysis_profile_list()) == 1
    assert db.find_analysis_profile_by_name('Other') is None
