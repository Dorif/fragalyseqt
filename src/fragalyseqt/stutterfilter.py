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

"""Stutter peak detection and labelling for STR data.

Algorithm (multi-rule bp-window space)
──────────────────────────────────────
Each panel marker carries ``stutter`` — a list of bp-window rules:

    {"type": "minus" | "plus", "ratio": float, "min_bp": float, "max_bp": float}

This supports multiple minus and/or plus stutters per locus (e.g. -4 bp and
-2 bp minus stutters in D1S1656 / D19S433 / SE33 / FGA, -2 repeats in
GeneMarker, or multiple plus stutters in DYS19).

For each locus, typed alleles are processed from tallest to shortest so that a
peak already suppressed as stutter cannot cascade-suppress another peak.  For
each active parent peak (size ``sz_p``, height ``h_p``), any other peak in the
same locus (typed allele, virtual allele, or ``MARKER:OL``) at distance
``dist`` (``sz_p - sz_c`` for "minus", ``sz_c - sz_p`` for "plus") falling
inside ``[min_bp, max_bp]`` with ``h_c / h_p < ratio`` is cleared to ``""``.

Thresholds come exclusively from the panel's per-marker stutter rules.
Markers without stutter rules are skipped (no filtering applied).
ILS and unlabelled peaks are never modified.
"""


from .setvar import CHANNEL_COLOR

# Reverse map: colour word → 1-based channel index
_COLOR_TO_CHANNEL = {v: k for k, v in CHANNEL_COLOR.items()}


def _classify_label(label, marker):
    """Classify *label* for bp-window stutter filtering within *marker*.

    Returns ``(is_candidate, is_parent)``:
      * Typed / virtual allele of *marker* → ``(True, True)``
      * ``<marker>:OL``                    → ``(True, False)``
      * Blank, ILS, ``?``, or another marker's label → ``(False, False)``
    """
    if not label or label in ("ILS", "OL"):
        return False, False
    if ":" in label:
        lbl_marker, allele_part = label.split(":", 1)
        if lbl_marker != marker:
            return False, False
    else:
        allele_part = label
    if allele_part == "OL":
        return True, False
    if not allele_part or allele_part == "?":
        return False, False
    return True, True


def _apply_rules_filter(result, locus_idx, peaksizes, peakheights,
                        marker, rules):
    """Filter stutter peaks in *locus_idx* using per-window bp *rules*."""
    active_rules = []
    for rule in rules:
        if not isinstance(rule, dict):
            continue
        stype = rule.get("type")
        if stype not in ("minus", "plus"):
            continue
        try:
            thr = float(rule["ratio"])
            min_bp = float(rule["min_bp"])
            max_bp = float(rule["max_bp"])
        except (KeyError, TypeError, ValueError):
            continue
        if thr <= 0:
            continue
        if min_bp > max_bp:
            min_bp, max_bp = max_bp, min_bp
        active_rules.append((stype, thr, min_bp, max_bp))
    if not active_rules:
        return

    parents = []
    targets = []
    for i in locus_idx:
        is_cand, is_parent = _classify_label(result[i], marker)
        if is_cand:
            targets.append(i)
        if is_parent:
            parents.append(i)
    if not parents:
        return

    # Process parents from tallest to shortest so suppressed stutter peaks
    # cannot themselves act as parents for smaller peaks.
    parents.sort(key=lambda idx: (-float(peakheights[idx]), idx))

    for p_idx in parents:
        if not result[p_idx]:
            continue
        p_h = float(peakheights[p_idx])
        if p_h <= 0:
            continue
        p_sz = float(peaksizes[p_idx])
        for c_idx in targets:
            if c_idx == p_idx or not result[c_idx]:
                continue
            c_h = float(peakheights[c_idx])
            c_sz = float(peaksizes[c_idx])
            diff = c_sz - p_sz
            for stype, thr, min_bp, max_bp in active_rules:
                dist = -diff if stype == "minus" else diff
                if min_bp <= dist <= max_bp and c_h / p_h < thr:
                    result[c_idx] = ""
                    break


def apply_stutter_filter(peaksizes, peakheights, peakchannels, peakalleles,
                         panel, dye_names,):
    """Return a copy of *peakalleles* with stutter peaks relabelled.

    Parameters
    ----------
    peaksizes, peakheights, peakchannels : array-like
        Parallel peak data arrays from FileState.
    peakalleles : list[str]
        Allele labels as assigned by assign_alleles() and ILS stamping.
        Expected format: "MARKER_NAME:allele" (or "MARKER_NAME:OL").
    panel : dict
        The currently selected panel dict (marker_name → marker_info).
        marker_info may contain a "stutter" list of bp-window rules; markers
        without stutter rules are skipped.
    dye_names : list[str]
        state.Dye — dye names in channel order.

    Returns
    -------
    list[str]
        New allele label list; input is not mutated.
    """
    result = list(peakalleles)
    for marker, info in panel.items():
        rules = info.get("stutter")
        if not isinstance(rules, list) or not rules:
            continue
        dye = info.get("dye")
        if not dye:
            continue
        ch_idx = _COLOR_TO_CHANNEL.get(dye.lower())
        if ch_idx is None:
            continue
        # Indices of all peaks in this locus.
        locus_idx = [i for i, (ch, sz) in enumerate(zip(peakchannels,
                                                        peaksizes))
                     if int(ch) == ch_idx and
                     (info["min_size"] <= float(sz) <= info["max_size"])]
        if not locus_idx:
            continue

        _apply_rules_filter(
            result, locus_idx, peaksizes, peakheights, marker, rules)

    return result
