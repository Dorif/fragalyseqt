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

import pytest
from fragalyseqt.freqdb import FrequencyTable
from fragalyseqt.forensicstats import (
    AlleleCall, RELATIONSHIPS,
    verbal_conclusion,
    locus_rmp, combined_rmp, identity_lr,
    locus_ki, combined_ki,
)

HALF_SIB = RELATIONSHIPS['Half Siblings']
FIRST_COS = RELATIONSHIPS['First Cousins']
UNRELATED = RELATIONSHIPS['Unrelated']
IDENTICAL = RELATIONSHIPS['Identical twins']
PARENT_CHILD = RELATIONSHIPS['Parent-Child']


@pytest.fixture
def book_table():
    return FrequencyTable(
        name='book', panel='', population='book',
        markers={
            'D3S1358': {'15': 0.331, '17': 0.239},
            'vWA':     {'14': 0.200, '15': 0.035, '19': 0.150},
            'FGA':     {'22': 0.178, '23': 0.150},
        }
    )


# ---------------------------------------------------------------------------
# RELATIONSHIPS catalogue
# ---------------------------------------------------------------------------

def test_relationships_k_sum_to_one():
    for rel in RELATIONSHIPS.values():
        assert abs(rel.k0 + rel.k1 + rel.k2 - 1.0) < 1e-9, rel.name


# ---------------------------------------------------------------------------
# verbal_conclusion (SWGDAM 2016 scale)
# ---------------------------------------------------------------------------

def test_verbal_extremely_strong():
    assert verbal_conclusion(6.1) == 'Extremely strong support'

def test_verbal_very_strong():
    assert verbal_conclusion(5.0) == 'Very strong support'

def test_verbal_strong():
    assert verbal_conclusion(3.0) == 'Strong support'

def test_verbal_moderate():
    assert verbal_conclusion(1.5) == 'Moderate support'

def test_verbal_limited():
    assert verbal_conclusion(0.1) == 'Limited support'

def test_verbal_inconclusive():
    assert verbal_conclusion(0.0) == 'Inconclusive'

def test_verbal_exclusion():
    assert verbal_conclusion(-1.0) == 'Supports exclusion'


# ---------------------------------------------------------------------------
# locus_rmp
# ---------------------------------------------------------------------------

def test_locus_rmp_het_theta0(book_table):
    assert abs(locus_rmp(book_table, 'D3S1358', '15', '17') - 2*0.331*0.239) < 1e-9

def test_locus_rmp_homo_theta0(book_table):
    assert abs(locus_rmp(book_table, 'FGA', '22', '22') - 0.178**2) < 1e-9

def test_locus_rmp_theta0_equals_no_theta(book_table):
    a = locus_rmp(book_table, 'D3S1358', '15', '17', theta=0.0)
    b = locus_rmp(book_table, 'D3S1358', '15', '17')
    assert a == b

def test_locus_rmp_homo_theta_increases_probability(book_table):
    p0 = locus_rmp(book_table, 'FGA', '22', '22', theta=0.0)
    p1 = locus_rmp(book_table, 'FGA', '22', '22', theta=0.03)
    assert p1 > p0

def test_combined_rmp_is_product(book_table):
    calls = [AlleleCall('D3S1358', '15', '17'), AlleleCall('FGA', '22', '22')]
    expected = (locus_rmp(book_table, 'D3S1358', '15', '17') *
                locus_rmp(book_table, 'FGA', '22', '22'))
    assert abs(combined_rmp(book_table, calls) - expected) < 1e-12

def test_identity_lr_inverse_of_rmp(book_table):
    calls = [AlleleCall('D3S1358', '15', '17')]
    assert abs(identity_lr(book_table, calls) * combined_rmp(book_table, calls) - 1.0) < 1e-9


# ---------------------------------------------------------------------------
# locus_ki — book example (Fung & Hu 2008, Table 5.3, p.82), θ=0
# ---------------------------------------------------------------------------

def test_ki_d3s1358_half_sib(book_table):
    lr = locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'), HALF_SIB)
    assert abs(lr - 1.401) < 0.001

def test_ki_vwa_half_sib(book_table):
    lr = locus_ki(book_table, 'vWA', ('14', '15'), ('15', '19'), HALF_SIB)
    assert abs(lr - 4.071) < 0.001

def test_ki_fga_half_sib(book_table):
    lr = locus_ki(book_table, 'FGA', ('22', '22'), ('22', '23'), HALF_SIB)
    assert abs(lr - 1.904) < 0.001

def test_ki_d3s1358_first_cousin(book_table):
    lr = locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'), FIRST_COS)
    assert abs(lr - 1.2) < 0.001

def test_ki_vwa_first_cousin(book_table):
    lr = locus_ki(book_table, 'vWA', ('14', '15'), ('15', '19'), FIRST_COS)
    assert abs(lr - 2.536) < 0.001

def test_ki_fga_first_cousin(book_table):
    lr = locus_ki(book_table, 'FGA', ('22', '22'), ('22', '23'), FIRST_COS)
    assert abs(lr - 1.452) < 0.001

def test_ki_unrelated_no_shared_is_k0(book_table):
    lr = locus_ki(book_table, 'D3S1358', ('15', '17'), ('14', '13'), UNRELATED)
    assert abs(lr - 1.0) < 1e-9

def test_ki_identical_twins_no_shared_is_zero(book_table):
    assert locus_ki(book_table, 'D3S1358', ('15', '17'), ('14', '13'), IDENTICAL) == 0.0

def test_ki_unrelated_any_genotype_is_one(book_table):
    assert abs(locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'), UNRELATED) - 1.0) < 1e-9
    assert abs(locus_ki(book_table, 'FGA',     ('22', '22'), ('22', '22'), UNRELATED) - 1.0) < 1e-9

def test_ki_profile_order_symmetric(book_table):
    lr1 = locus_ki(book_table, 'vWA', ('14', '15'), ('15', '19'), HALF_SIB)
    lr2 = locus_ki(book_table, 'vWA', ('15', '19'), ('14', '15'), HALF_SIB)
    assert abs(lr1 - lr2) < 1e-9

def test_combined_ki_is_product(book_table):
    calls1 = [AlleleCall('D3S1358', '15', '17'), AlleleCall('FGA', '22', '22')]
    calls2 = [AlleleCall('D3S1358', '15', '17'), AlleleCall('FGA', '22', '23')]
    ki = combined_ki(book_table, calls1, calls2, HALF_SIB)
    assert abs(ki - 1.401 * 1.904) < 0.01


# ---------------------------------------------------------------------------
# locus_ki — the k2 term of Fung & Hu Table 5.5 row 5 (both heterozygous,
# two shared alleles).  Every book example above uses a relationship with
# k2 = 0 (half sibs, first cousins, unrelated), so none of them exercises
# the k2 term; these tests cover that gap for Identical twins (k2 = 1) and
# Full Siblings (k2 = 0.25).
#
# Table 5.5 row 5 (p. 87):
#   LR = k0 + { k1(1+2θ)[2θ + (1−θ)(pi+pj)] + k2(1+θ)(1+2θ) }
#            / { 2[θ + (1−θ)pi][θ + (1−θ)pj] }
# ---------------------------------------------------------------------------

def test_ki_twins_het_equals_inverse_rmp(book_table):
    # For identical twins (k0=k1=0, k2=1) the kinship index must equal 1/RMP:
    # the two profiles are the same person's genotype.  Independent of how
    # Table 5.5 is transcribed.
    for marker, a1, a2 in (('D3S1358', '15', '17'), ('vWA', '14', '15')):
        ki = locus_ki(book_table, marker, (a1, a2), (a1, a2), IDENTICAL)
        rmp = locus_rmp(book_table, marker, a1, a2)
        assert abs(ki - 1.0 / rmp) < 1e-9, marker

def test_ki_twins_hom_equals_inverse_rmp(book_table):
    ki = locus_ki(book_table, 'FGA', ('22', '22'), ('22', '22'), IDENTICAL)
    rmp = locus_rmp(book_table, 'FGA', '22', '22')
    assert abs(ki - 1.0 / rmp) < 1e-9

def test_ki_twins_het_equals_inverse_rmp_with_theta(book_table):
    for theta in (0.01, 0.03):
        ki = locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'),
                      IDENTICAL, theta)
        rmp = locus_rmp(book_table, 'D3S1358', '15', '17', theta)
        assert abs(ki - 1.0 / rmp) < 1e-9, theta

def test_ki_twins_het_matches_table_5_5_row_5(book_table):
    # k0=0, k1=0, k2=1, θ=0  =>  LR = 1 / (2 p15 p17)
    p15, p17 = 0.331, 0.239
    ki = locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'), IDENTICAL)
    assert abs(ki - 1.0 / (2 * p15 * p17)) < 1e-9

def test_ki_full_sibs_het_matches_table_5_5_row_5(book_table):
    # Full sibs: kappa = (0.25, 0.5, 0.25); Fung's k1 = kappa1/2 = 0.25.
    # LR = k0 + k1(pi+pj)/(2 pi pj) + k2/(2 pi pj)
    full_sib = RELATIONSHIPS['Full Siblings']
    p15, p17 = 0.331, 0.239
    expect = (full_sib.k0
              + (full_sib.k1 / 2) * (p15 + p17) / (2 * p15 * p17)
              + full_sib.k2 / (2 * p15 * p17))
    ki = locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'), full_sib)
    assert abs(ki - expect) < 1e-9

def test_ki_full_sibs_het_matches_table_5_5_row_5_with_theta(book_table):
    full_sib = RELATIONSHIPS['Full Siblings']
    p15, p17 = 0.331, 0.239
    for t in (0.01, 0.03):
        fi = t + (1 - t) * p15
        fj = t + (1 - t) * p17
        expect = (full_sib.k0
                  + (full_sib.k1 / 2) * (1 + 2*t) * (2*t + (1-t)*(p15 + p17))
                  / (2 * fi * fj)
                  + full_sib.k2 * (1 + t) * (1 + 2*t) / (2 * fi * fj))
        ki = locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'),
                      full_sib, t)
        assert abs(ki - expect) < 1e-9, t

def test_ki_k2_term_dominates_for_twins_over_full_sibs(book_table):
    # Sanity ordering: identical twins > full sibs > half sibs > unrelated
    # at a shared heterozygous locus.
    args = ('D3S1358', ('15', '17'), ('15', '17'))
    twins = locus_ki(book_table, *args, IDENTICAL)
    sibs = locus_ki(book_table, *args, RELATIONSHIPS['Full Siblings'])
    half = locus_ki(book_table, *args, HALF_SIB)
    unrel = locus_ki(book_table, *args, UNRELATED)
    assert twins > sibs > half > unrel


# ---------------------------------------------------------------------------
# Mathematical mutation estimation (Ohta-Kimura SMM), mutation matrix,
# mutation-aware kinship index, and Balding-Nichols theta estimation
# ---------------------------------------------------------------------------

def test_estimate_locus_mutation_spec_scales_with_diversity():
    from fragalyseqt.forensicstats import estimate_locus_mutation_spec

    low_div = FrequencyTable(
        name='sim', panel='', population='sim',
        markers={
            'LOW': {'8': 0.55, '9': 0.30, '10': 0.15},
            'HIGH': {str(k): 1.0 / 16.0 for k in range(10, 26)},
        },
    )
    s_low = estimate_locus_mutation_spec(low_div, 'LOW')
    s_high = estimate_locus_mutation_spec(low_div, 'HIGH')
    assert 5e-5 <= s_low.rate < s_high.rate <= 0.015
    assert s_low.male_rate > s_low.female_rate
    assert s_high.male_rate > s_high.female_rate

    # Missing marker returns sensible default; invalid Ne raises
    s_miss = estimate_locus_mutation_spec(low_div, 'ABSENT')
    assert 0.0001 <= s_miss.rate <= 0.01
    with pytest.raises(ValueError):
        estimate_locus_mutation_spec(low_div, 'LOW', ne=0)


def test_resolve_locus_mutation_spec_table_vs_fallback(book_table):
    from fragalyseqt.freqdb import load_bundled_mutation_rates
    from fragalyseqt.forensicstats import resolve_locus_mutation_spec

    mt = load_bundled_mutation_rates()
    spec_tbl, tag_tbl = resolve_locus_mutation_spec(
        book_table, 'FGA', mutation_table=mt, allow_math_fallback=True)
    assert spec_tbl is not None and tag_tbl == 'table'

    spec_est, tag_est = resolve_locus_mutation_spec(
        book_table, 'FGA', mutation_table=None, allow_math_fallback=True)
    assert spec_est is not None and tag_est == 'estimated'

    spec_none, tag_none = resolve_locus_mutation_spec(
        book_table, 'FGA', mutation_table=None, allow_math_fallback=False)
    assert spec_none is None and tag_none == ''


def test_build_mutation_matrix_stochastic_stationary_and_stepwise():
    from fragalyseqt.freqdb import LocusMutationSpec
    from fragalyseqt.forensicstats import build_mutation_matrix

    freqs = {'10': 0.10, '11': 0.25, '12': 0.35, '13': 0.20, '14': 0.10}
    spec = LocusMutationSpec(rate=0.002, range=0.1, rate2=1e-5)
    m = build_mutation_matrix(freqs, spec)

    # Row-stochastic
    for a, row in m.items():
        assert abs(sum(row.values()) - 1.0) < 1e-12
        for p in row.values():
            assert p >= 0.0

    # Exact detailed balance: p_a * M[a][b] == p_b * M[b][a]
    for a in freqs:
        for b in freqs:
            assert abs(freqs[a] * m[a][b] - freqs[b] * m[b][a]) < 1e-12

    # Stepwise decay from allele 10: 1-step (11) > 2-step (12) > 3-step (13)
    assert m['10']['11'] > m['10']['12'] > m['10']['13'] > 0.0


def test_locus_ki_with_mutation_limit_zero_and_symmetry():
    from fragalyseqt.freqdb import LocusMutationSpec
    from fragalyseqt.forensicstats import locus_ki_with_mutation

    tbl = FrequencyTable(
        name='m', panel='', population='m',
        markers={'M1': {
            '10': 0.25, '11': 0.30, '12': 0.20, '13': 0.15, '14': 0.10,
        }},
    )
    zero_spec = LocusMutationSpec(rate=0.0, range=0.1, rate2=0.0)
    mut_spec = LocusMutationSpec(rate=0.002, range=0.1, rate2=1e-5)
    pairs = [
        (('10', '10'), ('10', '10')),
        (('10', '10'), ('10', '11')),
        (('10', '10'), ('11', '11')),
        (('10', '10'), ('11', '12')),
        (('10', '11'), ('10', '11')),
        (('10', '11'), ('10', '12')),
        (('10', '11'), ('12', '13')),
    ]
    for theta in (0.0, 0.03, 0.25):
        for rel in RELATIONSHIPS.values():
            for g1, g2 in pairs:
                exact = locus_ki(tbl, 'M1', g1, g2, rel, theta)
                lim0 = locus_ki_with_mutation(
                    tbl, 'M1', g1, g2, rel, theta, mutation_spec=zero_spec)
                assert abs(exact - lim0) < 1e-9

                fwd = locus_ki_with_mutation(
                    tbl, 'M1', g1, g2, rel, theta, mutation_spec=mut_spec)
                rev = locus_ki_with_mutation(
                    tbl, 'M1', g2, g1, rel, theta, mutation_spec=mut_spec)
                assert abs(fwd - rev) < 1e-9


def test_locus_ki_with_mutation_rescues_discordant_parent_child():
    from fragalyseqt.freqdb import LocusMutationSpec
    from fragalyseqt.forensicstats import locus_ki_with_mutation

    tbl = FrequencyTable(
        name='m', panel='', population='m',
        markers={'FGA': {
            '20': 0.15, '21': 0.25, '22': 0.25, '23': 0.20, '24': 0.15,
        }},
    )
    spec = LocusMutationSpec(rate=0.0028, range=0.1, rate2=1e-5)
    assert locus_ki(tbl, 'FGA', ('20', '21'), ('22', '23'), PARENT_CHILD) == 0.0

    # 1-step mutation (21 -> 22) yields positive KI > 2-step mutation (21 -> 23)
    ki_1step = locus_ki_with_mutation(
        tbl, 'FGA', ('20', '21'), ('22', '24'), PARENT_CHILD, 0.01,
        mutation_spec=spec)
    ki_2step = locus_ki_with_mutation(
        tbl, 'FGA', ('20', '20'), ('22', '24'), PARENT_CHILD, 0.01,
        mutation_spec=spec)
    assert ki_1step > ki_2step > 0.0


def test_estimate_theta_wc_and_small_population():
    from fragalyseqt.forensicstats import (
        THETA_SPINBOX_MAX,
        estimate_theta_wc,
        estimate_theta_small_population,
    )

    t1 = FrequencyTable(
        name='Pop A', panel='', population='Pop A',
        markers={'M1': {'10': 0.5, '11': 0.5}},
        sample_sizes={'M1': 500},
    )
    t2_same = FrequencyTable(
        name='Pop B', panel='', population='Pop B',
        markers={'M1': {'10': 0.5, '11': 0.5}},
        sample_sizes={'M1': 500},
    )
    t2_diff = FrequencyTable(
        name='Pop C', panel='', population='Pop C',
        markers={'M1': {'10': 0.85, '11': 0.15}},
        sample_sizes={'M1': 500},
    )
    est_zero = estimate_theta_wc([t1, t2_same])
    assert est_zero.theta == pytest.approx(0.0, abs=1e-6)

    est_div = estimate_theta_wc([t1, t2_diff])
    assert 0.15 < est_div.theta <= THETA_SPINBOX_MAX
    assert est_div.n_populations == 2 and est_div.n_loci == 1

    # Pooled table is ignored when 2+ subpopulations are present
    pooled = FrequencyTable(
        name='STRidER 2025 — Entire Database', panel='',
        population='Entire Database',
        markers={'M1': {'10': 0.675, '11': 0.325}},
        sample_sizes={'M1': 1000},
    )
    est_with_pool = estimate_theta_wc([pooled, t1, t2_diff])
    assert est_with_pool.n_populations == 2
    assert est_with_pool.theta == pytest.approx(est_div.theta, abs=1e-9)

    with pytest.raises(ValueError):
        estimate_theta_wc([t1])

    # Small / isolated population formulas
    th_island = estimate_theta_small_population(100, migration_rate=0.01)
    assert th_island == pytest.approx(1.0 / (1.0 + 4.0 * 100 * 0.01))

    th_drift = estimate_theta_small_population(50, generations_isolated=20)
    assert th_drift == pytest.approx(1.0 - (1.0 - 1.0 / 100.0) ** 20)

    # Extreme bottleneck clamps cleanly at THETA_SPINBOX_MAX
    th_cap = estimate_theta_small_population(5, generations_isolated=500)
    assert th_cap == pytest.approx(THETA_SPINBOX_MAX)

    with pytest.raises(ValueError):
        estimate_theta_small_population(0)


def test_compare_kinship_csv_and_pdf_report_metadata():
    from fragalyseqt.freqdb import load_bundled_mutation_rates
    from fragalyseqt.comparison import compare_kinship, export_comparison_csv
    from fragalyseqt.pdfreport import _build_html

    tbl = FrequencyTable(
        name='ref', panel='', population='ref',
        markers={
            'D3S1358': {'15': 0.3, '16': 0.3, '17': 0.4},
            'FGA': {'21': 0.25, '22': 0.25, '23': 0.25, '24': 0.25},
        },
    )
    c1 = [AlleleCall('D3S1358', '15', '17'), AlleleCall('FGA', '21', '22')]
    c2 = [AlleleCall('D3S1358', '15', '16'), AlleleCall('FGA', '23', '24')]
    res = compare_kinship(
        c1, c2, tbl, PARENT_CHILD, theta=0.12,
        account_mutations=True,
        mutation_table=load_bundled_mutation_rates(),
        theta_source='island model Ne=50',
    )
    assert res.combined_stat > 0.0
    assert res.n_mutated == 1
    csv_out = export_comparison_csv(res)
    assert '0.120000' in csv_out
    assert 'island model Ne=50' in csv_out
    assert 'mutations_enabled,yes' in csv_out

    html_out = _build_html(res)
    assert '0.1200' in html_out
    assert 'island model Ne=50' in html_out
    assert 'discordant loci rescued: 1' in html_out


def test_compare_defaults_to_table_theta():
    from fragalyseqt.comparison import compare_identity, compare_kinship

    tbl = FrequencyTable(
        name='custom', panel='', population='custom',
        markers={
            'D3S1358': {'15': 0.25, '17': 0.25, '16': 0.5},
            'FGA': {'21': 0.2, '22': 0.3, '23': 0.5},
        },
        theta=0.07,
    )
    calls = [AlleleCall('D3S1358', '15', '17'), AlleleCall('FGA', '21', '22')]

    res_id = compare_identity(calls, calls, tbl)
    assert res_id.theta == pytest.approx(0.07)
    res_id_explicit = compare_identity(calls, calls, tbl, theta=0.0)
    assert res_id_explicit.theta == pytest.approx(0.0)
    assert res_id.combined_stat != pytest.approx(res_id_explicit.combined_stat)

    res_ki = compare_kinship(calls, calls, tbl, PARENT_CHILD)
    assert res_ki.theta == pytest.approx(0.07)
    res_ki_explicit = compare_kinship(calls, calls, tbl, PARENT_CHILD, theta=0.0)
    assert res_ki_explicit.theta == pytest.approx(0.0)
    assert res_ki.combined_stat != pytest.approx(res_ki_explicit.combined_stat)


def test_strider_pooled_alleles_in_identity_comparison():
    from fragalyseqt.comparison import compare_identity

    tbl = FrequencyTable(
        name='STRidER Pooled',
        panel='',
        population='Entire Database',
        markers={
            'D3S1358': {'15': 0.35, '16': 0.35, '17': 0.30},
            'Penta E': {
                '1': 0.004,
                '5': 0.10,
                '12': 0.50,
                '26': 0.3958,
                '99': 0.0002,
            },
        },
        sample_sizes={'D3S1358': 1000, 'Penta E': 1000},
    )
    floor_f = 5.0 / 2000.0  # 0.0025

    # Matching concrete short tail allele ('4' < min '5') uses pooled '1' freq (0.004)
    q = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '4', '12')]
    r = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '4', '12')]
    res = compare_identity(q, r, tbl, theta=0.0)
    assert res.n_loci == 2 and res.n_excluded == 0
    pe = next(l for l in res.loci if l.marker == 'Penta E')
    assert pe.included is True
    assert pe.freq_a1 == pytest.approx(0.004)
    assert 'pooled <min bin (1)' in pe.note

    # Matching concrete long tail allele ('28' > max '26') uses pooled '99' floored by 5/(2N)
    q_long = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '12', '28')]
    res_long = compare_identity(q_long, q_long, tbl, theta=0.0)
    pe_long = next(l for l in res_long.loci if l.marker == 'Penta E')
    assert pe_long.included is True
    assert pe_long.freq_a2 == pytest.approx(floor_f)
    assert 'pooled >max bin (99)' in pe_long.note

    # Pooled code '1' vs '<5' matches; pooled '1' vs concrete '4' is unresolved (NOT exclusion)
    q_code = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '1', '12')]
    r_lt = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '<5', '12')]
    res_eq = compare_identity(q_code, r_lt, tbl, theta=0.0)
    assert res_eq.n_loci == 2 and res_eq.verbal_scale != 'Supports exclusion'

    res_unres = compare_identity(q_code, r, tbl, theta=0.0)
    pe_u = next(l for l in res_unres.loci if l.marker == 'Penta E')
    assert pe_u.included is False
    assert 'unresolved' in pe_u.note
    assert 'profile mismatch' not in pe_u.note
    assert res_unres.verbal_scale != 'Supports exclusion'
    assert res_unres.n_loci == 1

    # Pooled code '1' vs incompatible interior allele '5' IS a genuine exclusion
    r_bad = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '5', '12')]
    res_excl = compare_identity(q_code, r_bad, tbl, theta=0.0)
    pe_x = next(l for l in res_excl.loci if l.marker == 'Penta E')
    assert pe_x.included is False
    assert 'profile mismatch' in pe_x.note
    assert res_excl.verbal_scale == 'Supports exclusion'


def test_strider_pooled_alleles_in_kinship_mutations_and_fst():
    from fragalyseqt.comparison import compare_kinship
    from fragalyseqt.freqdb import LocusMutationSpec
    from fragalyseqt.forensicstats import (
        estimate_locus_mutation_spec,
        estimate_theta_wc,
        locus_ki_with_mutation,
    )

    tbl_with_pooled = FrequencyTable(
        name='Pop A',
        panel='',
        population='Pop A',
        markers={
            'D3S1358': {'15': 0.35, '16': 0.35, '17': 0.30},
            'Penta E': {
                '1': 0.004,
                '5': 0.20,
                '12': 0.45,
                '26': 0.345,
                '99': 0.001,
            },
        },
        sample_sizes={'D3S1358': 1000, 'Penta E': 1000},
    )
    tbl_named_only = FrequencyTable(
        name='Pop A clean',
        panel='',
        population='Pop A',
        markers={
            'D3S1358': {'15': 0.35, '16': 0.35, '17': 0.30},
            'Penta E': {'5': 0.20, '12': 0.45, '26': 0.345},
        },
        sample_sizes={'D3S1358': 1000, 'Penta E': 1000},
    )

    # Kinship: pooled '1' vs concrete compatible tail allele '4' is unresolved (not KI=0)
    parent = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '1', '26')]
    child = [AlleleCall('D3S1358', '15', '16'), AlleleCall('Penta E', '4', '12')]
    res_ki = compare_kinship(parent, child, tbl_with_pooled, PARENT_CHILD, theta=0.0)
    pe_ki = next(l for l in res_ki.loci if l.marker == 'Penta E')
    assert pe_ki.included is False
    assert 'unresolved' in pe_ki.note
    assert res_ki.combined_stat > 0.0

    # Kinship: concrete shared tail allele ('4') uses pooled '1' frequency and annotates bin
    parent_c = [AlleleCall('D3S1358', '15', '17'), AlleleCall('Penta E', '4', '26')]
    res_shared = compare_kinship(parent_c, child, tbl_with_pooled, PARENT_CHILD, theta=0.0)
    pe_sh = next(l for l in res_shared.loci if l.marker == 'Penta E')
    assert pe_sh.included is True
    assert pe_sh.freq_a1 == pytest.approx(0.004)
    assert 'pooled <min bin (1)' in pe_sh.note

    # Mutation rate SMM estimate ignores pooled '1'/'99' bins
    spec_with = estimate_locus_mutation_spec(tbl_with_pooled, 'Penta E')
    spec_clean = estimate_locus_mutation_spec(tbl_named_only, 'Penta E')
    assert spec_with.rate == pytest.approx(spec_clean.rate)

    # Mutation-aware KI excludes unobserved pooled bins from transition universe
    mspec = LocusMutationSpec(rate=0.0016, range=0.1, rate2=1e-5)
    ki_with = locus_ki_with_mutation(
        tbl_with_pooled, 'Penta E', ('5', '12'), ('12', '26'), PARENT_CHILD, 0.01,
        mutation_spec=mspec)
    ki_clean = locus_ki_with_mutation(
        tbl_named_only, 'Penta E', ('5', '12'), ('12', '26'), PARENT_CHILD, 0.01,
        mutation_spec=mspec)
    assert ki_with == pytest.approx(ki_clean, rel=1e-9)

    # Empirical Weir-Cockerham F_ST excludes pooled '1'/'99' bins
    pop_b_with = FrequencyTable(
        name='Pop B',
        panel='',
        population='Pop B',
        markers={'Penta E': {'1': 0.05, '5': 0.20, '12': 0.45, '26': 0.345, '99': 0.05}},
        sample_sizes={'Penta E': 1000},
    )
    est = estimate_theta_wc([tbl_with_pooled, pop_b_with], markers=['Penta E'])
    assert est.theta == pytest.approx(0.0, abs=1e-9)


def test_flexible_kinship_hypotheses_h1_vs_h2(book_table):
    import math
    from fragalyseqt.comparison import compare_kinship, export_comparison_csv
    from fragalyseqt.forensicstats import (
        combined_ki,
        locus_kinship_lr,
        verbal_conclusion,
    )
    from fragalyseqt.pdfreport import _build_html

    full_sib = RELATIONSHIPS['Full Siblings']
    calls = [
        AlleleCall('D3S1358', '15', '17'),
        AlleleCall('vWA', '14', '15'),
        AlleleCall('FGA', '22', '23'),
    ]

    # 1. Default H2=Unrelated matches classic locus_ki and combined_ki
    assert locus_kinship_lr(
        book_table, 'D3S1358', ('15', '17'), ('15', '17'), full_sib, UNRELATED
    ) == pytest.approx(
        locus_ki(book_table, 'D3S1358', ('15', '17'), ('15', '17'), full_sib)
    )

    # 2. Arbitrary pair H1 vs H2 equals KI(H1) / KI(H2) and obeys symmetry
    lr_fs_hs = combined_ki(book_table, calls, calls, full_sib, alt_rel=HALF_SIB)
    lr_hs_fs = combined_ki(book_table, calls, calls, HALF_SIB, alt_rel=full_sib)
    expected_ratio = (
        combined_ki(book_table, calls, calls, full_sib)
        / combined_ki(book_table, calls, calls, HALF_SIB)
    )
    assert lr_fs_hs == pytest.approx(expected_ratio, rel=1e-9)
    assert lr_fs_hs * lr_hs_fs == pytest.approx(1.0, rel=1e-9)

    # 3. With theta > 0 the common Unrelated denominator cancels identically
    lr_theta = combined_ki(
        book_table, calls, calls, full_sib, theta=0.03, alt_rel=HALF_SIB)
    expected_theta = (
        combined_ki(book_table, calls, calls, full_sib, theta=0.03)
        / combined_ki(book_table, calls, calls, HALF_SIB, theta=0.03)
    )
    assert lr_theta == pytest.approx(expected_theta, rel=1e-9)

    # 4. Identical profiles under Unrelated vs Full Siblings strongly favor H2
    res_unrel_vs_fs = compare_kinship(
        calls, calls, book_table, UNRELATED, theta=0.0, alt_rel=full_sib)
    assert res_unrel_vs_fs.relationship == 'Unrelated'
    assert res_unrel_vs_fs.alt_relationship == 'Full Siblings'
    assert res_unrel_vs_fs.combined_stat < 1.0
    assert res_unrel_vs_fs.log10_stat < 0.0
    assert 'for H2 (Full Siblings)' in res_unrel_vs_fs.verbal_scale

    # 5. Identical hypotheses (H1 == H2) yield LR = 1 (Inconclusive)
    res_same = compare_kinship(
        calls, calls, book_table, full_sib, theta=0.0, alt_rel=full_sib)
    assert res_same.combined_stat == pytest.approx(1.0)
    assert res_same.log10_stat == pytest.approx(0.0)
    assert res_same.verbal_scale == 'Inconclusive (H1 = H2)'

    # 6. CSV and PDF HTML reports carry both H1 and H2
    res_fs_hs = compare_kinship(
        calls, calls, book_table, full_sib, theta=0.0, alt_rel=HALF_SIB)
    assert 'for H1 (Full Siblings)' in res_fs_hs.verbal_scale
    csv_out = export_comparison_csv(res_fs_hs)
    assert 'relationship,Full Siblings' in csv_out
    assert 'alt_relationship,Half Siblings' in csv_out
    html_out = _build_html(res_fs_hs)
    assert 'H1: Full Siblings' in html_out
    assert 'H2: Half Siblings' in html_out

    # 7. One-sided exclusion of H2 (Unrelated vs Parent-Child with no shared allele)
    p1 = [AlleleCall('D3S1358', '15', '15'), AlleleCall('vWA', '14', '15')]
    p2 = [AlleleCall('D3S1358', '17', '17'), AlleleCall('vWA', '14', '15')]
    res_h2_excl = compare_kinship(
        p1, p2, book_table, UNRELATED, theta=0.0, alt_rel=PARENT_CHILD)
    assert math.isinf(res_h2_excl.combined_stat) and res_h2_excl.combined_stat > 0
    assert res_h2_excl.verbal_scale == (
        'Excludes H2 (Parent-Child); supports H1 (Unrelated)')
    assert '&infin;' in _build_html(res_h2_excl)

    # 8. Mutual exclusion (Parent-Child vs Identical twins on discordant locus)
    res_both_excl = compare_kinship(
        p1, p2, book_table, PARENT_CHILD, theta=0.0, alt_rel=IDENTICAL)
    assert math.isnan(res_both_excl.combined_stat)
    assert math.isnan(res_both_excl.log10_stat)
    assert res_both_excl.verbal_scale == (
        'Both H1 (Parent-Child) and H2 (Identical twins) excluded')
    html_both = _build_html(res_both_excl)
    assert 'N/A' in html_both
    assert 'both excl.' in html_both
    assert verbal_conclusion(float('nan'), 'Parent-Child', 'Identical twins') == (
        'Both H1 (Parent-Child) and H2 (Identical twins) excluded')

