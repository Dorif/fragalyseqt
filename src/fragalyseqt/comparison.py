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

# Profile comparison orchestration for identity LR and kinship KI.
#
# allele_calls_from_state() extracts allele calls from a FileState object
# (duck-typed: needs .peakalleles and .peakheights parallel lists).
# Allele labels in peakalleles use the format "MARKER:ALLELE"; ILS, OL and
# empty entries are skipped. The two tallest distinct alleles per marker are
# taken as allele1/allele2.
#
# compare_identity(): per-locus LR = 1/RMP for matching loci, excludes
# mismatched loci with note "profile mismatch".
# compare_kinship(): per-locus KI from Fung & Hu Table 5.5.
# Both functions exclude loci absent from the frequency table.

from __future__ import annotations
from csv import writer
from io import StringIO
from math import isfinite, isinf, isnan, log10
from .forensicstats import (AlleleCall, Relationship, RELATIONSHIPS,
                            locus_kinship_lr, resolve_locus_mutation_spec,
                            locus_rmp, verbal_conclusion, ComparisonResult,
                            LocusResult, DEFAULT_EFFECTIVE_POP_SIZE,)
from .freqdb import (FrequencyTable, MutationRateTable,
                     classify_allele_lookup, parse_pooled_allele,
                     allele_compatible_with_pooled,
                     STRIDER_SHORT_BIN, STRIDER_LONG_BIN,
                     _normalize_allele)


_SEX_MARKERS = frozenset(['amel', 'amelogenin'])
_Y_MARKERS = frozenset(['yindel', 'y_indel'])


def _norm_marker(name: str) -> str:
    return name.strip().lower().replace(' ', '_').replace('-', '_')


def _absent_note(marker: str) -> str:
    n = _norm_marker(marker)
    if n in _SEX_MARKERS:
        return 'sex marker'
    if n in _Y_MARKERS:
        return 'Y-chromosome marker'
    return 'not in freq table'


def _marker_index(table: FrequencyTable) -> dict[str, str]:
    return {_norm_marker(k): k for k in table.markers}


def _resolve(index: dict[str, str], marker: str) -> str | None:
    if marker in index.values():
        return marker
    return index.get(_norm_marker(marker))


def _canonical_allele(allele: str) -> str:
    """Normalise allele for statistical lookup/comparison, collapsing '<X'/'1'
    to STRIDER_SHORT_BIN ('1') and '>X'/'99' to STRIDER_LONG_BIN ('99').
    """
    side, _ = parse_pooled_allele(allele)
    if side == 'short':
        return STRIDER_SHORT_BIN
    if side == 'long':
        return STRIDER_LONG_BIN
    return _normalize_allele(allele)


def _pooled_bin_note(sources: set[str]) -> str:
    parts: list[str] = []
    if 'pooled_short' in sources:
        parts.append('pooled <min bin (1)')
    if 'pooled_long' in sources:
        parts.append('pooled >max bin (99)')
    return ', '.join(parts)


def _append_note(base: str, extra: str) -> str:
    if not extra:
        return base
    if not base:
        return extra
    return f'{base}; {extra}'


def _identity_genotype_status(
        g1: tuple[str, str],
        g2: tuple[str, str],
        marker_freqs: dict[str, float] | None,
) -> str:
    """Classify genotype pair for identity comparison with STRidER pooled bins.

    Returns:
      - ``'match'``: exact match after normalisation (including same-side
        pooled designations like ``'1'`` and ``'<5'``)
      - ``'unresolved_short'`` / ``'unresolved_long'`` / ``'unresolved_pooled'``:
        one profile carries a pooled code and the other carries a concrete
        allele compatible with that tail bin (not a genetic exclusion, but
        allele identity cannot be established)
      - ``'mismatch'``: genuine genetic contradiction (exclusion)
    """
    c1 = (_canonical_allele(g1[0]), _canonical_allele(g1[1]))
    c2 = (_canonical_allele(g2[0]), _canonical_allele(g2[1]))
    if sorted(c1) == sorted(c2):
        return 'match'

    def _pair_compat(x: str, y: str) -> str | None:
        cx, cy = _canonical_allele(x), _canonical_allele(y)
        if cx == cy:
            return 'exact'
        sx, _ = parse_pooled_allele(x)
        sy, _ = parse_pooled_allele(y)
        if sx is not None and sy is None:
            if allele_compatible_with_pooled(y, x, marker_freqs):
                return sx
        elif sy is not None and sx is None:
            if allele_compatible_with_pooled(x, y, marker_freqs):
                return sy
        return None

    for pairing in (((g1[0], g2[0]), (g1[1], g2[1])),
                    ((g1[0], g2[1]), (g1[1], g2[0]))):
        r0 = _pair_compat(*pairing[0])
        r1 = _pair_compat(*pairing[1])
        if r0 is not None and r1 is not None:
            sides = {r for r in (r0, r1) if r in ('short', 'long')}
            if sides == {'short'}:
                return 'unresolved_short'
            if sides == {'long'}:
                return 'unresolved_long'
            return 'unresolved_pooled'
    return 'mismatch'


def _kinship_pooled_ambiguity(
        g1: tuple[str, str],
        g2: tuple[str, str],
        marker_freqs: dict[str, float] | None,
) -> str | None:
    """Detect ambiguous allele sharing between a pooled designation ('1'/'99'/
    '<X'/'>X') in one profile and a concrete tail allele in the other profile.
    """
    sides: set[str] = set()
    for x in g1:
        sx, _ = parse_pooled_allele(x)
        if sx is None:
            continue
        for y in g2:
            if parse_pooled_allele(y)[0] is None and allele_compatible_with_pooled(
                    y, x, marker_freqs):
                sides.add(sx)
    for y in g2:
        sy, _ = parse_pooled_allele(y)
        if sy is None:
            continue
        for x in g1:
            if parse_pooled_allele(x)[0] is None and allele_compatible_with_pooled(
                    x, y, marker_freqs):
                sides.add(sy)
    if not sides:
        return None
    if sides == {'short'}:
        return 'pooled <min allele — unresolved'
    if sides == {'long'}:
        return 'pooled >max allele — unresolved'
    return 'pooled tail allele — unresolved'


def allele_calls_from_state(state) -> list[AlleleCall]:
    by_marker: dict[str, list[tuple[str, float]]] = {}
    corr_heights = getattr(state, 'peakheights_corrected', None)
    heights = (
        corr_heights
        if (corr_heights is not None
            and len(corr_heights) == len(state.peakalleles))
        else state.peakheights
    )
    for allele_str, height in zip(state.peakalleles, heights):
        if not allele_str or allele_str in ('OL', 'ILS'):
            continue
        if ':' not in allele_str:
            continue
        marker, allele = allele_str.split(':', 1)
        # Defensive strip for legacy saved sessions that may hold '*' suffixes.
        allele = allele.rstrip('*')
        if not allele or allele in ('OL', '?'):
            continue
        by_marker.setdefault(marker, []).append((allele, float(height)))

    calls = []
    for marker, pairs in by_marker.items():
        pairs.sort(key=lambda x: -x[1])
        seen: list[str] = []
        for allele, _ in pairs:
            if allele not in seen:
                seen.append(allele)
            if len(seen) == 2:
                break
        if not seen:
            continue
        calls.append(AlleleCall(marker=marker, allele1=seen[0],
                     allele2=seen[1] if len(seen) > 1 else None,))
    return calls


def compare_identity(calls_q: list[AlleleCall], calls_r: list[AlleleCall],
                     table: FrequencyTable, theta: float | None = None,
                     theta_source: str = '',
                     ) -> ComparisonResult:
    if theta is None:
        theta = float(table.theta)
    map_q = {c.marker: c for c in calls_q}
    map_r = {c.marker: c for c in calls_r}
    n_only_q = len(set(map_q) - set(map_r))
    n_only_r = len(set(map_r) - set(map_q))
    idx = _marker_index(table)

    loci: list[LocusResult] = []
    for marker in sorted(set(map_q) & set(map_r)):
        q = map_q[marker]
        r = map_r[marker]
        a1q = q.allele1
        a2q = q.allele2 or q.allele1
        a1r = r.allele1
        a2r = r.allele2 or r.allele1

        tkey = _resolve(idx, marker)
        if tkey is None:
            note = _absent_note(marker)
            status = _identity_genotype_status((a1q, a2q), (a1r, a2r), None)
            if note == 'sex marker':
                if status == 'mismatch':
                    note = 'sex marker — sex discordance'
            elif status == 'mismatch':
                note += ' — profile mismatch'
            elif status != 'match':
                note += ' — pooled tail allele unresolved'
            loci.append(LocusResult(marker, (a1q, q.allele2), (a1r, r.allele2),
                                    table.min_freq, None, 0.0, False, note))
            continue

        marker_freqs = table.markers.get(tkey)
        p1, src1 = classify_allele_lookup(table, tkey, a1q)
        if _canonical_allele(a2q) != _canonical_allele(a1q):
            p2, src2 = classify_allele_lookup(table, tkey, a2q)
        else:
            p2, src2 = None, src1
        _, src1r = classify_allele_lookup(table, tkey, a1r)
        _, src2r = classify_allele_lookup(table, tkey, a2r)
        pooled_note = _pooled_bin_note({src1, src2, src1r, src2r})

        status = _identity_genotype_status((a1q, a2q), (a1r, a2r), marker_freqs)
        if status == 'mismatch':
            rmp = locus_rmp(table, tkey, _canonical_allele(a1q),
                            _canonical_allele(a2q), theta)
            loci.append(LocusResult(
                marker, (a1q, q.allele2), (a1r, r.allele2),
                p1, p2, 1.0 / rmp if rmp > 0 else 0.0,
                False, _append_note('profile mismatch', pooled_note)))
            continue

        if status != 'match':
            if status == 'unresolved_short':
                unres_note = 'pooled <min allele — unresolved'
            elif status == 'unresolved_long':
                unres_note = 'pooled >max allele — unresolved'
            else:
                unres_note = 'pooled tail allele — unresolved'
            loci.append(LocusResult(
                marker, (a1q, q.allele2), (a1r, r.allele2),
                p1, p2, 0.0, False, unres_note))
            continue

        rmp = locus_rmp(table, tkey, _canonical_allele(a1q),
                        _canonical_allele(a2q), theta)
        lr = 1.0 / rmp if rmp > 0 else float('inf')
        loci.append(LocusResult(marker, (a1q, q.allele2), (a1r, r.allele2),
                                p1, p2, lr, True, pooled_note))

    return _build_result('identity', None, table, loci, n_only_q, n_only_r,
                         theta=theta, theta_source=theta_source)


def compare_kinship(
        calls1: list[AlleleCall],
        calls2: list[AlleleCall],
        table: FrequencyTable,
        rel: Relationship,
        theta: float | None = None,
        *,
        alt_rel: Relationship | None = None,
        account_mutations: bool = False,
        mutation_table: MutationRateTable | None = None,
        allow_math_fallback: bool = True,
        effective_pop_size: float = DEFAULT_EFFECTIVE_POP_SIZE,
        theta_source: str = '',
) -> ComparisonResult:
    if theta is None:
        theta = float(table.theta)
    effective_alt = alt_rel if alt_rel is not None else RELATIONSHIPS['Unrelated']
    map1 = {c.marker: c for c in calls1}
    map2 = {c.marker: c for c in calls2}
    n_only_q = len(set(map1) - set(map2))
    n_only_r = len(set(map2) - set(map1))
    idx = _marker_index(table)

    loci: list[LocusResult] = []
    used_sources: set[str] = set()
    n_mutated = 0

    for marker in sorted(set(map1) & set(map2)):
        c1 = map1[marker]
        c2 = map2[marker]
        a1 = (c1.allele1, c1.allele2 or c1.allele1)
        a2 = (c2.allele1, c2.allele2 or c2.allele1)

        tkey = _resolve(idx, marker)
        if tkey is None:
            n_shared = len(frozenset(a1) & frozenset(a2))
            base_note = _absent_note(marker)
            if n_shared == 0:
                note = base_note + ' — no shared alleles'
            elif n_shared == 1:
                note = base_note + ' — 1 shared allele'
            else:
                note = base_note
            loci.append(LocusResult(marker, a1, a2, table.min_freq, None,
                                    0.0, False, note))
            continue

        marker_freqs = table.markers.get(tkey)
        p1, src1 = classify_allele_lookup(table, tkey, c1.allele1)
        if c1.allele2:
            p2, src2 = classify_allele_lookup(table, tkey, c1.allele2)
        else:
            p2, src2 = None, src1
        _, src3 = classify_allele_lookup(table, tkey, a2[0])
        _, src4 = classify_allele_lookup(table, tkey, a2[1])
        pooled_note = _pooled_bin_note({src1, src2, src3, src4})

        ambig_note = _kinship_pooled_ambiguity(a1, a2, marker_freqs)
        if ambig_note is not None:
            loci.append(LocusResult(marker, a1, a2, p1, p2, 0.0, False,
                                    ambig_note))
            continue

        ca1 = (_canonical_allele(a1[0]), _canonical_allele(a1[1]))
        ca2 = (_canonical_allele(a2[0]), _canonical_allele(a2[1]))

        note = ''
        if account_mutations:
            spec, src_tag = resolve_locus_mutation_spec(
                table, tkey,
                mutation_table=mutation_table,
                allow_math_fallback=allow_math_fallback,
                ne=effective_pop_size,
            )
            if spec is not None:
                used_sources.add(src_tag)
                ki = locus_kinship_lr(
                    table, tkey, ca1, ca2, rel,
                    alt_rel=effective_alt, theta=theta, mutation_spec=spec)
                n_shared = len(set(ca1) & set(ca2))
                src_lbl = 'math SMM' if src_tag == 'estimated' else 'table'
                needs_mut = (
                    (rel.k1 + rel.k2 > 0)
                    or (effective_alt.k1 + effective_alt.k2 > 0)
                )
                if n_shared == 0 and needs_mut:
                    n_mutated += 1
                    note = f'mutation (μ={spec.rate:.4g}, {src_lbl})'
                elif src_tag == 'estimated':
                    note = f'μ≈{spec.rate:.4g} (math SMM)'
            else:
                ki = locus_kinship_lr(
                    table, tkey, ca1, ca2, rel,
                    alt_rel=effective_alt, theta=theta)
                note = 'no mutation rate'
        else:
            ki = locus_kinship_lr(
                table, tkey, ca1, ca2, rel,
                alt_rel=effective_alt, theta=theta)

        if isnan(ki):
            note = _append_note(note, 'excludes both H1 and H2')
        elif isinf(ki):
            note = _append_note(note, f'excludes H2 ({effective_alt.name})')
        elif ki == 0.0:
            note = _append_note(note, f'excludes H1 ({rel.name})')

        loci.append(LocusResult(marker, a1, a2, p1, p2, ki, True,
                                _append_note(note, pooled_note)))

    mut_source = ''
    if account_mutations:
        if used_sources == {'table'}:
            mut_source = (mutation_table.name
                          if mutation_table is not None else 'Mutation table')
        elif used_sources == {'estimated'}:
            mut_source = 'Mathematical SMM estimate (Ohta-Kimura)'
        elif 'table' in used_sources and 'estimated' in used_sources:
            t_lbl = (mutation_table.name
                     if mutation_table is not None else 'Mutation table')
            mut_source = f'{t_lbl} + Mathematical SMM fallback'

    return _build_result(
        'kinship', rel.name, table, loci, n_only_q, n_only_r,
        theta=theta,
        theta_source=theta_source,
        mutations_enabled=account_mutations,
        mutation_source=mut_source,
        n_mutated=n_mutated,
        alt_relationship=effective_alt.name,
    )


def _build_result(mode: str, relationship: str | None, table: FrequencyTable,
                  loci: list[LocusResult],
                  n_only_q: int = 0, n_only_r: int = 0,
                  *,
                  theta: float = 0.0,
                  theta_source: str = '',
                  mutations_enabled: bool = False,
                  mutation_source: str = '',
                  n_mutated: int = 0,
                  alt_relationship: str | None = None) -> ComparisonResult:
    included = [locus for locus in loci if locus.included]
    n_excl = len(loci) - len(included)

    # In identity mode a locus where the two profiles differ is an exclusion:
    # one person cannot carry two different genotypes at the same marker.
    # Dropping such loci from the product would let a handful of matching
    # loci outvote any number of contradictions, so a single genuine
    # mismatch decides the comparison. Loci that merely could not be
    # evaluated (marker absent from the frequency table with identical
    # alleles) carry no genetic contradiction and must not trigger this.
    # Sex discordance counts: one person has one sex.
    excluding = [locus for locus in loci
                 if not locus.included
                 and ('profile mismatch' in locus.note
                      or 'sex discordance' in locus.note)]

    if excluding or not included:
        combined = 0.0
        lg = float('-inf')
    else:
        has_nan = any(isnan(locus.locus_stat) for locus in included)
        has_zero = any(locus.locus_stat == 0.0 for locus in included)
        has_inf = any(isinf(locus.locus_stat) for locus in included)
        if has_nan or (has_zero and has_inf):
            combined = float('nan')
            lg = float('nan')
        elif has_zero:
            combined = 0.0
            lg = float('-inf')
        elif has_inf:
            combined = float('inf')
            lg = float('inf')
        else:
            combined = 1.0
            for locus in included:
                combined *= locus.locus_stat
            if isfinite(combined) and combined > 0.0:
                lg = log10(combined)
            else:
                lg = sum(log10(locus.locus_stat) for locus in included)

    return ComparisonResult(mode=mode, relationship=relationship,
                            freq_table=table.name, combined_stat=combined,
                            log10_stat=lg, n_loci=len(included),
                            n_excluded=n_excl,
                            verbal_scale=verbal_conclusion(
                                lg, h1=relationship, h2=alt_relationship),
                            loci=loci,
                            n_only_q=n_only_q, n_only_r=n_only_r,
                            theta=theta, theta_source=theta_source,
                            mutations_enabled=mutations_enabled,
                            mutation_source=mutation_source,
                            n_mutated=n_mutated,
                            alt_relationship=alt_relationship)


def search_profiles(db, calls: list[AlleleCall]) -> list[dict]:
    from .refprofile import list_profiles
    map_q = {
        _norm_marker(c.marker): frozenset([
            _normalize_allele(c.allele1),
            _normalize_allele(c.allele2 or c.allele1),
        ])
        for c in calls
    }
    results = []
    for p_info in list_profiles(db):
        alleles = db.get_reference_alleles(p_info['id'])
        map_p = {
            _norm_marker(a['marker']): frozenset([
                _normalize_allele(a['allele1']),
                _normalize_allele(a['allele2'] or a['allele1']),
            ])
            for a in alleles
        }
        common = set(map_q) & set(map_p)
        if not common:
            continue
        matched = sum(1 for m in common if map_q[m] == map_p[m])
        results.append({
            'id': p_info['id'],
            'name': p_info['name'],
            'role': p_info.get('role') or '',
            'matched': matched,
            'common': len(common),
        })
    results.sort(key=lambda x: (-x['matched'], -x['common']))
    return results


def search_profiles_multi(sources, calls: list[AlleleCall]) -> list[dict]:
    """Search for matching profiles across several databases at once.

    `sources` is a sequence of (source_key, label, db) triples, as accepted by
    refprofile.list_profiles_multi.  Results carry 'source' / 'source_label' /
    'db' alongside the usual fields and are ranked globally, so the best match
    wins no matter which database it lives in.  Profile ids are unique only
    within one database, hence every row keeps its own source.
    """
    results: list[dict] = []
    for source_key, label, db in sources:
        if db is None:
            continue
        for row in search_profiles(db, calls):
            row['source'] = source_key
            row['source_label'] = label
            row['db'] = db
            results.append(row)
    results.sort(key=lambda x: (-x['matched'], -x['common']))
    return results


def export_comparison_csv(result: ComparisonResult) -> str:
    buf = StringIO()
    w = writer(buf)
    w.writerow(['mode', result.mode])
    if result.relationship:
        w.writerow(['relationship', result.relationship])
    if result.alt_relationship:
        w.writerow(['alt_relationship', result.alt_relationship])
    w.writerow(['freq_table', result.freq_table])
    w.writerow(['theta', f'{result.theta:.6f}'])
    if result.theta_source:
        w.writerow(['theta_source', result.theta_source])
    if result.mode == 'kinship':
        w.writerow(['mutations_enabled',
                    'yes' if result.mutations_enabled else 'no'])
        if result.mutation_source:
            w.writerow(['mutation_source', result.mutation_source])
        if result.mutations_enabled:
            w.writerow(['n_mutated', result.n_mutated])
    w.writerow(['combined_stat', result.combined_stat])
    w.writerow(['log10_stat', result.log10_stat])
    w.writerow(['verbal_scale', result.verbal_scale])
    w.writerow(['n_loci', result.n_loci])
    w.writerow(['n_excluded', result.n_excluded])
    w.writerow(['n_only_profile1', result.n_only_q])
    w.writerow(['n_only_profile2', result.n_only_r])
    w.writerow([])
    w.writerow(['marker', 'profile1', 'profile2', 'p_a1', 'p_a2', 'locus_stat',
                'included', 'note'])
    for locus in result.loci:
        q = '/'.join(str(a) for a in locus.alleles_q if a is not None)
        r = '/'.join(str(a) for a in locus.alleles_r if a is not None)
        w.writerow([locus.marker, q, r, f'{locus.freq_a1:.6f}',
                    f'{locus.freq_a2:.6f}' if locus.freq_a2 is not None else '',
                    f'{locus.locus_stat:.6f}' if locus.included else '',
                    'yes' if locus.included else 'no', locus.note,])
    return buf.getvalue()
