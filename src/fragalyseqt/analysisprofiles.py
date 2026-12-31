# This file is part of FragalyseQt.
#
# FragalyseQt is free software: you can redistribute it and/or modify it under
# the terms of the GNU Affero General Public License as published by the Free
# Software Foundation, either version 3 of the License, or (at your option)
# any later version.

"""Named analysis-parameter profiles.

The built-in ``Default`` profile is virtual and read-only.  User profiles are
stored by :class:`fragalyseqt.database.SQLiteBackend`; replacing one inserts a
new row with ``supersedes_id`` and never changes the old row.
"""
from __future__ import annotations

import json

from .database import AnalysisProfileRecord

DEFAULT_PROFILE_NAME = 'Default'
ANALYSIS_PARAM_KEYS = (
    'min_height', 'min_width', 'min_prominence', 'halfwindow_width',
    'peak_window', 'baseline_correction',
    'size_standard', 'sizing_method',
    'panel', 'allele_min_height', 'homo_min_height', 'size_call',
)
_INT_SPECS = {
    'min_height': (1, 64000), 'min_width': (1, 16000),
    'min_prominence': (1, 64000), 'halfwindow_width': (1, 1000),
    'peak_window': (1, 4000), 'allele_min_height': (1, 64000),
    'homo_min_height': (0, 64000),
}
_BOOL_KEYS = ('baseline_correction', 'size_call')
_STRING_KEYS = ('size_standard', 'sizing_method', 'panel')
DEFAULT_ANALYSIS_PARAMS = {
    'min_height': 75, 'min_width': 4, 'min_prominence': 75,
    'halfwindow_width': 15, 'peak_window': 51,
    'baseline_correction': False,
    'size_standard': 'GS600LIZ',
    'sizing_method': 'Local Southern', 'panel': '',
    'allele_min_height': 100, 'homo_min_height': 200, 'size_call': False,
}


class AnalysisProfileConflict(ValueError):
    """The requested current name exists and overwrite was not confirmed."""

    def __init__(self, name, profile_id):
        self.name = name
        self.profile_id = profile_id
        super().__init__(
            'Analysis profile name already exists: ' + str(name))


def _as_bool(value, key):
    if isinstance(value, bool):
        return value
    if isinstance(value, str) and value.strip().lower() in ('true', '1'):
        return True
    if isinstance(value, str) and value.strip().lower() in ('false', '0'):
        return False
    raise ValueError('Invalid boolean value for %s: %r' % (key, value))


def normalize_analysis_params(params, defaults=None, *, ignore_unknown=False):
    """Return a complete, JSON-safe parameter mapping with validated values."""
    if not isinstance(params, dict):
        raise ValueError('params must be a mapping')
    unknown = set(params) - set(ANALYSIS_PARAM_KEYS)
    if unknown:
        if ignore_unknown:
            params = {k: v for k, v in params.items()
                      if k in ANALYSIS_PARAM_KEYS}
        else:
            raise ValueError('Unknown analysis parameter(s): '
                             + ', '.join(sorted(unknown)))
    result = dict(DEFAULT_ANALYSIS_PARAMS)
    if defaults:
        result.update(defaults)
    result.update(params)
    for key, (low, high) in _INT_SPECS.items():
        value = result[key]
        if isinstance(value, bool):
            raise ValueError('%s must be an integer' % key)
        try:
            value = int(value)
        except (TypeError, ValueError) as exc:
            raise ValueError('%s must be an integer' % key) from exc
        if value < low or value > high:
            raise ValueError('%s must be between %s and %s'
                             % (key, low, high))
        result[key] = value
    for key in _BOOL_KEYS:
        result[key] = _as_bool(result[key], key)
    for key in _STRING_KEYS:
        value = result[key]
        if value is None:
            value = ''
        if not isinstance(value, str):
            raise ValueError('%s must be a string' % key)
        result[key] = value.strip()
    if not result['size_standard'] or not result['sizing_method']:
        raise ValueError('size_standard and sizing_method are required')
    return result


def params_json(params, defaults=None):
    return json.dumps(normalize_analysis_params(params, defaults),
                      sort_keys=True, separators=(',', ':'))


def params_from_row(row):
    try:
        value = json.loads(row['params_json'])
    except (TypeError, ValueError) as exc:
        raise ValueError('Invalid stored analysis profile parameters') from exc
    return normalize_analysis_params(value, ignore_unknown=True)


def _clean_name(name):
    clean = (name or '').strip()
    if not clean:
        raise ValueError('Profile name is required')
    if clean.casefold() == DEFAULT_PROFILE_NAME.casefold():
        raise ValueError('The Default profile is read-only')
    return clean


def save_analysis_profile(db, name, params, created_by, overwrite=False,
                          new_name=None):
    """Save a profile, raising AnalysisProfileConflict on name conflict.

    ``new_name`` is the rename path after a conflict: it creates a distinct
    profile and never supersedes the old one.  ``overwrite`` creates a new
    version of the existing profile, preserving its history.
    """
    original = _clean_name(name)
    # Check-and-insert must be atomic: otherwise two concurrent API calls can
    # both observe a free name and create two current rows for it.
    with db.transaction():
        if new_name is not None:
            if overwrite:
                raise ValueError(
                    'new_name and overwrite are mutually exclusive')
            target = _clean_name(new_name)
            existing = db.find_analysis_profile_by_name(target)
            if existing:
                raise AnalysisProfileConflict(target, existing['id'])
            supersedes_id = None
        else:
            target = original
            existing = db.find_analysis_profile_by_name(target)
            if existing and not overwrite:
                raise AnalysisProfileConflict(target, existing['id'])
            supersedes_id = existing['id'] if existing and overwrite else None
        record = AnalysisProfileRecord(
            created_by=created_by, name=target,
            params_json=params_json(params), supersedes_id=supersedes_id)
        profile_id = db.store_analysis_profile(record)
    return {
        'status': 'saved', 'profile_id': profile_id, 'name': target,
        'supersedes_id': supersedes_id,
        'overwritten': supersedes_id is not None,
    }
