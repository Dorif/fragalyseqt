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

# Forensic STR statistics: RMP, identity LR, and kinship index (KI).
#
# Formulas follow Fung & Hu (2008) "Statistical DNA Forensics", Ch. 4–5.
# HWE case: Table 5.2. Subdivided-population (θ-corrected) case: Table 5.5.
# Mutation-aware kinship: Extended Stepwise transition matrix (Dawid et al.
# 2002; Familias model) stabilized against stationary allele frequencies,
# with Ohta-Kimura SMM heterozygosity / repeat-variance mathematical fallback
# when a locus is absent from the mutation rate table, and Weir & Cockerham
# (1984) empirical F_ST (θ) estimation across subpopulations.
#
# RELATIONSHIPS uses standard IBD notation (κ0, κ1, κ2).
# Fung's tables use (k0, 2k1, k2), so κ1 is halved when entering formulas.
# The helper _f(θ, p) = θ + (1−θ)p appears throughout both tables.

from __future__ import annotations
from collections import Counter
from dataclasses import dataclass, field
from math import floor

from .freqdb import (
    FrequencyTable,
    LocusMutationSpec,
    MutationRateTable,
    get_allele_freq,
    get_locus_mutation_spec,
    is_pooled_allele,
    _normalize_allele,
)


@dataclass
class AlleleCall:
    marker: str
    allele1: str
    allele2: str | None


@dataclass
class Relationship:
    name: str
    k0: float
    k1: float
    k2: float


RELATIONSHIPS: dict[str, Relationship] = {
    'Identical twins': Relationship('Identical twins', 0, 0, 1),
    'Parent-Child': Relationship('Parent-Child', 0, 1, 0),
    'Full Siblings': Relationship('Full Siblings', 0.25, 0.5, 0.25),
    'Half Siblings': Relationship('Half Siblings', 0.5, 0.5, 0),
    'Grandparent-Grandchild': Relationship('Grandparent-Grandchild', 0.5, 0.5,
                                           0),
    'Uncle-Niece': Relationship('Uncle-Niece', 0.5, 0.5, 0),
    'First Cousins': Relationship('First Cousins', 0.75, 0.25, 0),
    'Unrelated': Relationship('Unrelated', 1, 0, 0),
}


@dataclass
class LocusResult:
    marker: str
    alleles_q: tuple
    alleles_r: tuple
    freq_a1: float
    freq_a2: float | None
    locus_stat: float
    included: bool
    note: str


@dataclass
class ComparisonResult:
    mode: str
    relationship: str | None
    freq_table: str
    combined_stat: float
    log10_stat: float
    n_loci: int
    n_excluded: int
    verbal_scale: str
    loci: list[LocusResult] = field(default_factory=list)
    n_only_q: int = 0
    n_only_r: int = 0
    theta: float = 0.0
    theta_source: str = ''
    mutations_enabled: bool = False
    mutation_source: str = ''
    n_mutated: int = 0
    alt_relationship: str | None = None


def _verbal_support_tier(abs_log10: float) -> str:
    if abs_log10 > 6:
        return 'Extremely strong support'
    if abs_log10 > 4:
        return 'Very strong support'
    if abs_log10 > 2:
        return 'Strong support'
    if abs_log10 > 1:
        return 'Moderate support'
    return 'Limited support'


def verbal_conclusion(
        log10_stat: float,
        h1: str | None = None,
        h2: str | None = None,
) -> str:
    """SWGDAM 2016 verbal equivalent for a log10 likelihood ratio.

    With default ``h1=None, h2=None`` (identity mode or legacy callers) and
    for standard kinship against ``Unrelated``, preserves the classic
    positive-tier / ``Inconclusive`` / ``Supports exclusion`` labels.
    When comparing two general hypotheses ``H1`` vs ``H2`` (``h2`` is not
    ``None`` and ``h2 != 'Unrelated'``), symmetric support tiers indicate
    whether the evidence favours ``H1`` (log10 > 0) or ``H2`` (log10 < 0).
    """
    from math import isinf, isnan

    if isnan(log10_stat):
        if h1 and h2:
            return f'Both H1 ({h1}) and H2 ({h2}) excluded'
        return 'Both hypotheses excluded'

    if h1 and h2 and h1 == h2:
        return 'Inconclusive (H1 = H2)'

    custom_h2 = bool(h1 and h2 and h2 != 'Unrelated')

    if isinf(log10_stat):
        if log10_stat > 0:
            if custom_h2:
                return f'Excludes H2 ({h2}); supports H1 ({h1})'
            return 'Extremely strong support'
        if custom_h2:
            return f'Excludes H1 ({h1}); supports H2 ({h2})'
        return 'Supports exclusion'

    if log10_stat > 0:
        tier = _verbal_support_tier(log10_stat)
        if custom_h2:
            return f'{tier} for H1 ({h1})'
        return tier

    if log10_stat == 0:
        return 'Inconclusive'

    if custom_h2:
        tier = _verbal_support_tier(-log10_stat)
        return f'{tier} for H2 ({h2})'
    return 'Supports exclusion'


def _f(theta: float, p: float) -> float:
    return theta + (1.0 - theta) * p


def locus_rmp(table: FrequencyTable, marker: str,
              allele1: str, allele2: str,
              theta: float = 0.0) -> float:
    a1 = _normalize_allele(allele1)
    a2 = _normalize_allele(allele2)
    p1 = get_allele_freq(table, marker, a1)
    p2 = get_allele_freq(table, marker, a2)
    denom = (1.0 + theta) * (1.0 + 2.0 * theta)
    if a1 == a2:
        fi = _f(theta, p1)
        return (theta + fi) * (2.0 * theta + fi) / denom
    return 2.0 * _f(theta, p1) * _f(theta, p2) / denom


def combined_rmp(table: FrequencyTable,
                 calls: list[AlleleCall],
                 theta: float = 0.0) -> float:
    result = 1.0
    for c in calls:
        a2 = c.allele2 if c.allele2 is not None else c.allele1
        result *= locus_rmp(table, c.marker, c.allele1, a2, theta)
    return result


def identity_lr(table: FrequencyTable,
                calls: list[AlleleCall],
                theta: float = 0.0) -> float:
    return 1.0 / combined_rmp(table, calls, theta)


def locus_ki(table: FrequencyTable, marker: str, profile1: tuple[str, str],
             profile2: tuple[str, str], rel: Relationship,
             theta: float = 0.0) -> float:
    a1 = _normalize_allele(profile1[0])
    a2 = _normalize_allele(profile1[1])
    b1 = _normalize_allele(profile2[0])
    b2 = _normalize_allele(profile2[1])

    get = lambda a: get_allele_freq(table, marker, a)
    k0, k1, k2 = rel.k0, rel.k1, rel.k2
    t = theta

    shared = list((Counter([a1, a2]) & Counter([b1, b2])).elements())
    n = len(shared)

    if n == 0:
        return k0

    if n == 2:
        if a1 == a2:
            fi = _f(t, get(a1))
            return (k0 + k1 * (1 + 2*t) / (2*t + fi)
                    + k2 * (1 + t) * (1 + 2*t) / ((t + fi) * (2*t + fi)))
        fi = _f(t, get(a1))
        fj = _f(t, get(a2))
        return (k0 + k1 * (1 + 2*t) * (fi + fj) / (4 * fi * fj)
                + k2 * (1 + t) * (1 + 2*t) / (2 * fi * fj))

    fi = _f(t, get(shared[0]))
    if a1 == a2 or b1 == b2:
        return k0 + k1 * (1 + 2*t) / (2 * (t + fi))
    return k0 + k1 * (1 + 2*t) / (4 * fi)


def combined_ki(table: FrequencyTable,
                calls1: list[AlleleCall],
                calls2: list[AlleleCall],
                rel: Relationship,
                theta: float = 0.0,
                alt_rel: Relationship | None = None) -> float:
    map1 = {c.marker: (c.allele1, c.allele2 or c.allele1) for c in calls1}
    map2 = {c.marker: (c.allele1, c.allele2 or c.allele1) for c in calls2}
    result = 1.0
    for marker in map1:
        if marker in map2:
            result *= locus_kinship_lr(
                table, marker, map1[marker], map2[marker], rel,
                alt_rel=alt_rel, theta=theta)
    return result


# ---------------------------------------------------------------------------
# Mathematical mutation-rate estimation (Ohta-Kimura SMM), stabilized
# Extended Stepwise mutation-aware kinship KI, and realistic Balding-Nichols
# (Weir & Cockerham 1984 / Hudson-Bhatia empirical F_ST & Wright 1/(1+4Ne m))
# ---------------------------------------------------------------------------

DEFAULT_EFFECTIVE_POP_SIZE = 10_000.0
THETA_SPINBOX_MAX = 0.50


def _parse_repeat_number(allele: str) -> tuple[int, int] | None:
    """Parse STR allele designation into (whole_repeats, micro_bp).

    Examples:
      '15'   -> (15, 0)
      '15.3' -> (15, 3)
      '1', '99', '<5', '>26' (STRidER pooled rare bins) -> None
    """
    s = _normalize_allele(allele).strip()
    if is_pooled_allele(s):
        return None
    try:
        val = float(s)
    except ValueError:
        return None
    if val <= 1.0 or val >= 98.0:
        return None
    whole = int(floor(val + 1e-9))
    frac = round((val - whole) * 10)
    if frac < 0 or frac > 9:
        return None
    return whole, int(frac)


def estimate_locus_mutation_spec(
        table: FrequencyTable,
        marker: str,
        ne: float = DEFAULT_EFFECTIVE_POP_SIZE,
) -> LocusMutationSpec:
    """Mathematically estimate STR locus mutation parameters from allele
    frequencies when no empirical mutation-rate table entry is available.

    Uses the Ohta & Kimura (1973) Stepwise Mutation Model (SMM) equilibrium
    relationship between expected heterozygosity H_e = 1 - sum(p_i^2) and
    scaled mutation rate 4*N_e*mu:
        1 / (1 - H_e)^2 - 1 = 8 * N_e * mu_SMM
        => mu_SMM = ((1 - H_e)^(-2) - 1) / (8 * N_e)
    Combined (log-geometric mean when numeric repeat counts exist) with the
    SMM repeat-variance estimator Var(repeat) = 2 * N_e * mu_var (Moran 1975)
    for integer alleles so multi-step / broad-spectrum loci and compact loci
    are both calibrated realistically without requiring internet or external
    tables. Clamped to forensic autosomal STR bounds [5e-5, 0.015].
    """
    if ne <= 0:
        raise ValueError("Effective population size ne must be > 0")
    freqs = table.markers.get(marker)
    if not freqs:
        # Case-insensitive fallback lookup
        low = marker.strip().lower().replace(' ', '_').replace('-', '_')
        for k, v in table.markers.items():
            if k.strip().lower().replace(' ', '_').replace('-', '_') == low:
                freqs = v
                break
    if not freqs:
        return LocusMutationSpec(
            rate=0.0012,
            female_rate=0.0004,
            male_rate=0.0020,
            range=0.1,
            rate2=1e-5,
        )

    named_freqs = {
        a: p for a, p in freqs.items()
        if p > 0 and not is_pooled_allele(a)
    }
    src_freqs = named_freqs if named_freqs else {
        a: p for a, p in freqs.items() if p > 0
    }
    total = sum(src_freqs.values())
    if total <= 0:
        return LocusMutationSpec(
            rate=0.0012,
            female_rate=0.0004,
            male_rate=0.0020,
            range=0.1,
            rate2=1e-5,
        )

    norm_p = {a: p / total for a, p in src_freqs.items()}
    hom = sum(p * p for p in norm_p.values())
    # Guard against H_e -> 1 singularity
    hom = max(hom, 0.025)
    mu_het = max(1e-6, (1.0 / (hom * hom) - 1.0) / (8.0 * ne))

    int_weights: list[tuple[int, float]] = []
    micro_mass = 0.0
    for a, p in norm_p.items():
        parsed = _parse_repeat_number(a)
        if parsed is None:
            continue
        whole, frac = parsed
        if frac == 0:
            int_weights.append((whole, p))
        else:
            micro_mass += p

    int_total = sum(p for _, p in int_weights)
    if len(int_weights) >= 2 and int_total > 0.2:
        mean_r = sum(r * (p / int_total) for r, p in int_weights)
        var_r = sum(((r - mean_r) ** 2) * (p / int_total)
                    for r, p in int_weights)
        mu_var = max(1e-6, var_r / (2.0 * ne))
        # Blend SMM heterozygosity estimator (70% weight in log-space) with
        # repeat-variance estimator (30% weight) to dampen compound-repeat
        # modal gaps while preserving hypermutable tail signal.
        mu = (mu_het ** 0.7) * (mu_var ** 0.3)
    else:
        mu = mu_het

    mu = min(0.015, max(5e-5, mu))
    # Empirical human germline sex ratio for autosomal STRs is ~1:4 to 1:5
    # female:male (Ellegren 2000; AABB parentage summaries), with average mu.
    female_rate = round(0.4 * mu, 7)
    male_rate = round(1.6 * mu, 7)
    rate2 = min(5e-4, max(1e-6, round(mu * max(0.01, micro_mass), 8)))
    step_range = 0.15 if micro_mass > 0.15 else 0.10
    return LocusMutationSpec(
        rate=round(mu, 7),
        female_rate=female_rate,
        male_rate=male_rate,
        range=step_range,
        rate2=rate2,
    )


def build_mutation_matrix(
        allele_freqs: dict[str, float],
        spec: LocusMutationSpec,
) -> dict[str, dict[str, float]]:
    """Build a row-stochastic Extended Stepwise STR mutation transition matrix
    M[from_allele][to_allele] (Dawid et al. 2002 / Familias model) with
    Simon-type stationary stabilization so sum_i p_i M[i][j] ~= p_j.
    """
    alleles = list(allele_freqs.keys())
    if len(alleles) <= 1 or spec.rate <= 0:
        return {a: {b: (1.0 if a == b else 0.0) for b in alleles}
                for a in alleles}

    tot_p = sum(max(p, 1e-9) for p in allele_freqs.values())
    pi = {a: max(allele_freqs[a], 1e-9) / tot_p for a in alleles}
    parsed = {a: _parse_repeat_number(a) for a in alleles}

    mu = min(max(spec.rate, 0.0), 0.25)
    r_geom = min(max(spec.range, 1e-3), 0.9)
    mu2 = min(max(spec.rate2, 0.0), mu * 0.5)

    raw_m: dict[str, dict[str, float]] = {}
    for a in alleles:
        pa = parsed[a]
        same_class_weights: dict[str, float] = {}
        diff_class_targets: list[str] = []
        for b in alleles:
            if b == a:
                continue
            pb = parsed[b]
            if pa is not None and pb is not None:
                if pa[1] == pb[1]:
                    step = abs(pa[0] - pb[0])
                    if step >= 1:
                        same_class_weights[b] = r_geom ** (step - 1)
                else:
                    diff_class_targets.append(b)
            else:
                diff_class_targets.append(b)

        row: dict[str, float] = {b: 0.0 for b in alleles}
        w_sum = sum(same_class_weights.values())
        n_diff = len(diff_class_targets)

        if w_sum > 0 and n_diff > 0:
            eff_mu1 = max(0.0, mu - mu2)
            eff_mu2 = mu2
            for b, w in same_class_weights.items():
                row[b] = eff_mu1 * (w / w_sum)
            diff_pi_sum = sum(pi[b] for b in diff_class_targets)
            for b in diff_class_targets:
                row[b] = eff_mu2 * (pi[b] / diff_pi_sum)
        elif w_sum > 0:
            for b, w in same_class_weights.items():
                row[b] = mu * (w / w_sum)
        elif n_diff > 0:
            diff_pi_sum = sum(pi[b] for b in diff_class_targets)
            for b in diff_class_targets:
                row[b] = mu * (pi[b] / diff_pi_sum)

        row[a] = max(0.0, 1.0 - sum(row.values()))
        raw_m[a] = row

    # Stationary stabilization (Metropolis-Hastings detailed-balance projection
    # onto pi): guarantees pi_a * M[a][b] == pi_b * M[b][a], so allele
    # frequencies remain invariant across generations and LR is order-symmetric!
    stab: dict[str, dict[str, float]] = {
        a: {b: 0.0 for b in alleles} for a in alleles
    }
    for idx_a, a in enumerate(alleles):
        for b in alleles[idx_a + 1:]:
            flux = 0.5 * (pi[a] * raw_m[a][b] + pi[b] * raw_m[b][a])
            p_ab = min(0.5, flux / pi[a])
            p_ba = min(0.5, flux / pi[b])
            # Re-equalize if clipping occurred
            clipped_flux = min(pi[a] * p_ab, pi[b] * p_ba)
            stab[a][b] = clipped_flux / pi[a]
            stab[b][a] = clipped_flux / pi[b]

    # Rescale off-diagonal rates uniformly if needed so average locus mutation
    # rate sum_a pi_a (1 - stab[a][a]) matches requested mu closely while
    # preserving exact detailed balance pi_a M[a][b] == pi_b M[b][a].
    avg_off = sum(
        pi[a] * sum(stab[a][b] for b in alleles if b != a)
        for a in alleles
    )
    if avg_off > 1e-15 and mu > 0:
        max_row_off = max(
            sum(stab[a][b] for b in alleles if b != a) for a in alleles
        )
        scale = mu / avg_off
        if max_row_off * scale > 0.49:
            scale = 0.49 / max_row_off
        for a in alleles:
            for b in alleles:
                if a != b:
                    stab[a][b] *= scale

    for a in alleles:
        off = sum(stab[a][b] for b in alleles if b != a)
        stab[a][a] = max(0.0, 1.0 - off)

    return stab


def _mat_pow(
        mat: dict[str, dict[str, float]],
        alleles: list[str],
        steps: int,
) -> dict[str, dict[str, float]]:
    if steps <= 0:
        return {
            a: {b: (1.0 if a == b else 0.0) for b in alleles}
            for a in alleles
        }
    if steps == 1:
        return mat
    cur = mat
    for _ in range(steps - 1):
        nxt = {a: {b: 0.0 for b in alleles} for a in alleles}
        for a in alleles:
            row_a = cur[a]
            for k in alleles:
                wak = row_a[k]
                if wak == 0.0:
                    continue
                row_k = mat[k]
                for b in alleles:
                    nxt[a][b] += wak * row_k[b]
        cur = nxt
    return cur


_MEIOSIS_STEPS_K1: dict[str, int] = {
    'Identical twins': 0,
    'Parent-Child': 1,
    'Full Siblings': 2,
    'Half Siblings': 2,
    'Grandparent-Grandchild': 2,
    'Uncle-Niece': 3,
    'First Cousins': 4,
    'Unrelated': 0,
}


def resolve_locus_mutation_spec(
        table: FrequencyTable,
        marker: str,
        mutation_table: MutationRateTable | None = None,
        allow_math_fallback: bool = True,
        ne: float = DEFAULT_EFFECTIVE_POP_SIZE,
) -> tuple[LocusMutationSpec | None, str]:
    """Return `(LocusMutationSpec, source_tag)` for `marker`.

    `source_tag` is `'table'` when found in `mutation_table`, `'estimated'`
    when mathematically estimated via Ohta-Kimura SMM from `table`, or `''`
    when unavailable and `allow_math_fallback=False`.
    """
    spec = get_locus_mutation_spec(mutation_table, marker)
    if spec is not None:
        return spec, 'table'
    if allow_math_fallback:
        return estimate_locus_mutation_spec(table, marker, ne=ne), 'estimated'
    return None, ''


def locus_ki_with_mutation(
        table: FrequencyTable,
        marker: str,
        alleles1: tuple[str, str],
        alleles2: tuple[str, str],
        rel: Relationship,
        theta: float = 0.0,
        mutation_spec: LocusMutationSpec | None = None,
) -> float:
    """Compute per-locus Kinship Index (KI) incorporating Balding-Nichols θ
    and stabilized Extended Stepwise germline mutations.

    Mathematical properties:
    - When `mutation_spec is None` or `mutation_spec.rate <= 0` or `rel` has
      0 meioses (`Identical twins`, `Unrelated`), reduces *identically* to
      `locus_ki()` (Fung & Hu Table 5.5).
    - Because `M` satisfies detailed balance `pi_a M[a][b] = pi_b M[b][a]`
      and the subdivided-population transition is symmetrized across
      directions, the likelihood ratio is strictly symmetric with respect to
      profile order (`alleles1`, `alleles2`) for all θ >= 0.
    """
    exact_no_mut = locus_ki(table, marker, alleles1, alleles2, rel, theta)
    if mutation_spec is None or mutation_spec.rate <= 0.0:
        return exact_no_mut
    if rel.k1 == 0.0 and rel.k2 == 0.0:
        return exact_no_mut

    m_steps = _MEIOSIS_STEPS_K1.get(rel.name, 2 if rel.k1 > 0 else 0)
    if m_steps == 0 and rel.k2 > 0 and rel.name == 'Identical twins':
        return exact_no_mut

    a, b = _normalize_allele(alleles1[0]), _normalize_allele(alleles1[1])
    c, d = _normalize_allele(alleles2[0]), _normalize_allele(alleles2[1])

    # Build normalized allele-frequency universe including any observed alleles.
    # STRidER pooled tail bins ('1' = <min, '99' = >max) are excluded from the
    # background transition universe because they aggregate multiple unnamed
    # rare alleles rather than representing a single repeat state; if a pooled
    # code is explicitly present in an observed genotype it is still added below.
    raw_marker = table.markers.get(marker, {})
    allele_freqs: dict[str, float] = {}
    for al_k, f_val in raw_marker.items():
        if f_val <= 0:
            continue
        al_norm = _normalize_allele(al_k)
        if is_pooled_allele(al_norm):
            continue
        allele_freqs[al_norm] = float(f_val)
    for al_obs in (a, b, c, d):
        if al_obs not in allele_freqs:
            allele_freqs[al_obs] = get_allele_freq(table, marker, al_obs)

    mat1 = build_mutation_matrix(allele_freqs, mutation_spec)
    universe = list(mat1.keys())
    m_k1 = _mat_pow(mat1, universe, max(1, m_steps))
    # For full siblings (k2 > 0), both shared alleles traverse 2 meioses each
    m_k2 = _mat_pow(mat1, universe, 2) if rel.k2 > 0 else m_k1

    # Subdivided-population joint probability P(seq | Hd, theta) under
    # Dirichlet-multinomial / Balding-Nichols sampling (Fung & Hu Table 5.4):
    def _dirichlet_prob(seq: tuple[str, ...]) -> float:
        counts: dict[str, int] = {}
        prob = 1.0
        for idx, al in enumerate(seq):
            k_prev = counts.get(al, 0)
            p_al = get_allele_freq(table, marker, al)
            if idx == 0:
                num = p_al
                den = 1.0
            else:
                num = k_prev * theta + (1.0 - theta) * p_al
                den = 1.0 + (idx - 1) * theta
            prob *= num / den
            counts[al] = k_prev + 1
        return prob

    mult1 = 1.0 if a == b else 2.0
    mult2 = 1.0 if c == d else 2.0
    p_hd = mult1 * mult2 * _dirichlet_prob((a, b, c, d))
    if p_hd <= 0.0:
        return exact_no_mut

    pairs1 = [(a, b), (b, a)] if a != b else [(a, a)]
    pairs2 = [(c, d), (d, c)] if c != d else [(c, c)]

    def _directional_k1(p1: list[tuple[str, str]],
                        p2: list[tuple[str, str]]) -> float:
        total = 0.0
        for x1, x2 in p1:
            for y1, y2 in p2:
                total += 0.25 * (
                    _dirichlet_prob((x1, x2, y2)) * m_k1[x1][y1]
                    + _dirichlet_prob((x1, x2, y1)) * m_k1[x1][y2]
                    + _dirichlet_prob((x2, x1, y2)) * m_k1[x2][y1]
                    + _dirichlet_prob((x2, x1, y1)) * m_k1[x2][y2]
                )
        return total

    def _directional_k2(p1: list[tuple[str, str]],
                        p2: list[tuple[str, str]]) -> float:
        total = 0.0
        for x1, x2 in p1:
            p_two = _dirichlet_prob((x1, x2))
            for y1, y2 in p2:
                total += p_two * m_k2[x1][y1] * m_k2[x2][y2]
        return total

    # k0 component: 4 IBD-independent draws in the subpopulation = P(G1, G2 | Hd)
    p_k0 = p_hd
    # Symmetrize across G1->G2 and G2->G1 so KI is strictly order-symmetric
    # for all theta >= 0 while matching exact Table 5.5 as mu -> 0.
    p_k1 = (0.5 * (_directional_k1(pairs1, pairs2)
                   + _directional_k1(pairs2, pairs1))
            if rel.k1 > 0.0 else 0.0)
    p_k2 = (0.5 * (_directional_k2(pairs1, pairs2)
                   + _directional_k2(pairs2, pairs1))
            if rel.k2 > 0.0 else 0.0)

    p_hp = rel.k0 * p_k0 + rel.k1 * p_k1 + rel.k2 * p_k2
    return p_hp / p_hd


def locus_kinship_lr(
        table: FrequencyTable,
        marker: str,
        alleles1: tuple[str, str],
        alleles2: tuple[str, str],
        rel1: Relationship,
        alt_rel: Relationship | None = None,
        theta: float = 0.0,
        mutation_spec: LocusMutationSpec | None = None,
) -> float:
    """Compute per-locus likelihood ratio ``LR = P(G1, G2 | H1) / P(G1, G2 | H2)``.

    Because both ``locus_ki`` and ``locus_ki_with_mutation`` return
    ``P(G1, G2 | H) / P(G1, G2 | Unrelated)`` against the same Balding-Nichols
    baseline ``P(G1, G2 | Unrelated, theta)``, the general two-hypothesis LR
    equals ``KI(H1) / KI(H2)``:

    - When ``alt_rel`` is ``None`` or ``Unrelated`` ``(k0=1, k1=0, k2=0)``,
      returns ``KI(H1)`` directly without extra work.
    - When ``KI(H2) == 0`` and ``KI(H1) > 0`` (H2 strictly excluded), returns
      ``float('inf')``.
    - When both ``KI(H1) == 0`` and ``KI(H2) == 0`` (genotypes impossible
      under both hypotheses), returns ``float('nan')``.
    """
    use_mut = mutation_spec is not None and mutation_spec.rate > 0.0
    if use_mut:
        ki1 = locus_ki_with_mutation(
            table, marker, alleles1, alleles2, rel1, theta,
            mutation_spec=mutation_spec)
    else:
        ki1 = locus_ki(table, marker, alleles1, alleles2, rel1, theta)

    if alt_rel is None or (alt_rel.k0 == 1.0 and alt_rel.k1 == 0.0
                           and alt_rel.k2 == 0.0):
        return ki1

    if use_mut:
        ki2 = locus_ki_with_mutation(
            table, marker, alleles1, alleles2, alt_rel, theta,
            mutation_spec=mutation_spec)
    else:
        ki2 = locus_ki(table, marker, alleles1, alleles2, alt_rel, theta)

    if ki2 > 0.0:
        return ki1 / ki2
    if ki1 > 0.0:
        return float('inf')
    return float('nan')


@dataclass
class ThetaEstimate:
    theta: float
    per_locus: dict[str, float]
    n_populations: int
    n_loci: int
    method: str


def estimate_theta_wc(
        tables: list[FrequencyTable],
        markers: list[str] | set[str] | None = None,
) -> ThetaEstimate:
    """Realistic empirical estimation of Balding-Nichols θ (F_ST) across
    reference subpopulations using the Weir & Cockerham (1984) variance-
    component estimator (with sample-size weighting when `sample_sizes` are
    available, and Nei / Bhatia-Hudson finite-sample fallback when `N` is
    absent).

    Excludes pooled meta-tables named `'Entire Database'` or `'Combined'` when
    2 or more distinct regional/national subpopulation tables accompany them,
    so the pooled table does not artificially damp between-population variance.
    """
    if len(tables) < 2:
        raise ValueError(
            "At least 2 subpopulation frequency tables are required to "
            "estimate empirical Balding-Nichols θ (F_ST)."
        )

    non_pooled = [
        t for t in tables
        if t.population.strip().lower() not in (
            'entire database', 'combined', 'all', 'total',
        )
        and not t.name.strip().lower().endswith('entire database')
        and not t.name.strip().lower().endswith('combined')
    ]
    use_tables = non_pooled if len(non_pooled) >= 2 else list(tables)

    wanted_norm = (
        {m.strip().lower().replace(' ', '_').replace('-', '_') for m in markers}
        if markers is not None else None
    )

    # Map normalized marker name -> canonical display name and table entries
    marker_maps: list[dict[str, tuple[str, FrequencyTable]]] = []
    all_norm_keys: set[str] = set()
    canon_names: dict[str, str] = {}
    for t in use_tables:
        m_dict: dict[str, tuple[str, FrequencyTable]] = {}
        for m_name in t.markers:
            nk = m_name.strip().lower().replace(' ', '_').replace('-', '_')
            if wanted_norm is not None and nk not in wanted_norm:
                continue
            m_dict[nk] = (m_name, t)
            canon_names.setdefault(nk, m_name)
        marker_maps.append(m_dict)
        all_norm_keys.update(m_dict.keys())

    num_total = 0.0
    den_total = 0.0
    per_locus: dict[str, float] = {}

    for nk in sorted(all_norm_keys):
        present = [mm[nk] for mm in marker_maps if nk in mm]
        r = len(present)
        if r < 2:
            continue

        # Sample sizes (diploid individuals n_i -> 2*n_i gametes). Default
        # n_i = 250 when a table lacks explicit per-locus sample sizes.
        n_list: list[float] = []
        freqs_list: list[dict[str, float]] = []
        allele_set: set[str] = set()
        for orig_m, tbl in present:
            raw_f = tbl.markers[orig_m]
            # Exclude STRidER pooled tail bins ('1', '99') from empirical F_ST:
            # different populations pool different unnamed alleles into them.
            named_f = {
                al: v for al, v in raw_f.items()
                if v > 0 and not is_pooled_allele(al)
            }
            src_f = named_f if named_f else {
                al: v for al, v in raw_f.items() if v > 0
            }
            f_sum = sum(src_f.values())
            if f_sum <= 0:
                continue
            norm_f = {al: v / f_sum for al, v in src_f.items()}
            n_ind = 250.0
            if tbl.sample_sizes and tbl.sample_sizes.get(orig_m, 0) > 0:
                n_ind = float(tbl.sample_sizes[orig_m])
            n_list.append(n_ind)
            freqs_list.append(norm_f)
            allele_set.update(norm_f.keys())

        r = len(freqs_list)
        if r < 2 or not allele_set:
            continue

        n_sum = sum(n_list)
        n_bar = n_sum / r
        n_c = (n_sum - sum(ni * ni for ni in n_list) / n_sum) / (r - 1.0)
        if n_bar <= 1.0 or n_c <= 1.0:
            continue

        # Weir & Cockerham (1984) haploid/allele-frequency variance components
        # (under HWE within subpopulations, H_obs_i = 1 - sum_u p_iu^2,
        # Equivalent to Weir 1996 "Genetic Data Analysis II", Eq. 5.3):
        a_loc = 0.0
        abc_loc = 0.0
        for u in allele_set:
            p_i = [f.get(u, 0.0) for f in freqs_list]
            p_bar = sum(ni * pi for ni, pi in zip(n_list, p_i)) / n_sum
            if p_bar <= 0.0 or p_bar >= 1.0:
                continue
            s2 = sum(
                ni * (pi - p_bar) ** 2 for ni, pi in zip(n_list, p_i)
            ) / ((r - 1.0) * n_bar)
            # Expected heterozygosity factor within subpopulations
            h_bar = sum(
                ni * 2.0 * pi * (1.0 - pi) for ni, pi in zip(n_list, p_i)
            ) / n_sum

            # Variance components a (between), b (individuals within pop),
            # c (gametes within individuals; under HWE b + c = p_bar(1-p_bar) - ...):
            term_inner = (
                p_bar * (1.0 - p_bar)
                - ((r - 1.0) / r) * s2
            )
            a_u = (n_bar / n_c) * (
                s2 - (1.0 / (n_bar - 1.0)) * (term_inner - 0.25 * h_bar)
            )
            bc_u = (n_bar / (n_bar - 1.0)) * (
                term_inner - ((2.0 * n_bar - 1.0) / (4.0 * n_bar)) * h_bar
            )
            # Under pure allele-frequency HWE tables, 0.5*h_bar + bc_u simplifies
            # cleanly to a_u + b_u + c_u (total variance):
            denom_u = a_u + bc_u + 0.5 * h_bar
            if denom_u > 0.0:
                a_loc += a_u
                abc_loc += denom_u

        if abc_loc > 0.0:
            loc_theta = max(0.0, min(THETA_SPINBOX_MAX, a_loc / abc_loc))
            per_locus[canon_names[nk]] = loc_theta
            num_total += a_loc
            den_total += abc_loc

    if den_total <= 0.0 or not per_locus:
        raise ValueError(
            "No shared polymorphic STR markers found across the selected "
            "frequency tables to estimate θ."
        )

    overall = max(0.0, min(THETA_SPINBOX_MAX, num_total / den_total))
    return ThetaEstimate(
        theta=overall,
        per_locus=per_locus,
        n_populations=len(use_tables),
        n_loci=len(per_locus),
        method='Weir & Cockerham (1984) F_ST',
    )


def estimate_theta_small_population(
        effective_n: float,
        migration_rate: float = 0.005,
        generations_isolated: float | None = None,
) -> float:
    """Estimate Balding-Nichols coancestry θ for a small or isolated
    subpopulation from demographic parameters:

    - If `generations_isolated` (t) is provided (pure drift since founding /
      bottleneck of size `N_e`):
          θ(t) = 1 - (1 - 1 / (2 N_e))^t
      (Wright 1931 / Buckleton et al. 2005 for isolated endogamous communities).
    - Otherwise uses Wright's island-model equilibrium:
          θ = 1 / (1 + 4 N_e m)
      where `N_e` is effective subpopulation size and `m` is per-generation
      migration rate into the isolate.
    Clamped to `[0.0, THETA_SPINBOX_MAX]`.
    """
    if effective_n <= 0:
        raise ValueError("Effective population size N_e must be positive")
    if generations_isolated is not None and generations_isolated > 0:
        base = max(0.0, 1.0 - 1.0 / (2.0 * float(effective_n)))
        theta = 1.0 - (base ** float(generations_isolated))
    else:
        m = max(0.0, float(migration_rate))
        theta = 1.0 / (1.0 + 4.0 * float(effective_n) * m)
    return max(0.0, min(THETA_SPINBOX_MAX, theta))
