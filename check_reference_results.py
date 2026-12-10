#!/usr/bin/env python3
"""Check saved records with exact rational arithmetic, without SageMath.

This checks consistency of recorded results. It does not recompute a
hyperbolic structure, a certified cusp, or a finite-group epimorphism count.
"""
import argparse
from fractions import Fraction
import json
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def read_json(path):
    def unique(pairs):
        result = {}
        for key, value in pairs:
            require(key not in result, f'{path}: duplicate JSON key {key}')
            result[key] = value
        return result
    return json.loads(path.read_text(), object_pairs_hook=unique)


def bounds(row):
    require(isinstance(row, list) and len(row) == 3, 'Invalid interval triple')
    require(all(type(x) is int for x in row), 'Interval entries must be integers')
    a, b, d = row
    require(d > 0 and 0 < a < b, 'Invalid positive open interval')
    return Fraction(a, d), Fraction(b, d)


def check(expected, reference):
    geometry = read_json(reference / 'sage_geometry_run/sage_geometry.json')
    finite = read_json(reference / 'sage_peripheral_results.json')
    bridge = read_json(reference / 'sage_geometry_run/exact_bridge/exact_pd_bridge.json')
    require(set(geometry['exteriors']) == {'EK', 'EJ'}, 'Exterior records missing')
    require(set(geometry['M']) == {str(n) for n in range(-6, 8)}, 'M records missing')
    require(set(geometry['N']) == {str(n) for n in range(-27, 23)}, 'N records missing')
    require(set(expected['exteriors']) == {'EK', 'EJ'}, 'Expected exterior rows')
    require(set(expected['M_volume_intervals']) == set(geometry['M']), 'Expected M rows')
    require(set(expected['N_volume_intervals']) == set(geometry['N']), 'Expected N rows')
    intervals = {}
    for side in ('exteriors', 'M', 'N'):
        intervals[side] = {}
        for key, record in geometry[side].items():
            row = (expected['exteriors'][key]['volume_rational_interval']
                   if side == 'exteriors' else expected[side + '_volume_intervals'][key])
            require(record['volume_rational_interval'] == row, f'{side}/{key}: target mismatch')
            a, b = bounds(row)
            endpoints = record['exact_verified_endpoints']
            require(len(endpoints) == 2 and all(isinstance(x, str) for x in endpoints),
                    f'{side}/{key}: exact endpoints must be strings')
            lo, hi = map(Fraction, endpoints)
            require(a < lo <= hi < b, f'{side}/{key}: recorded endpoints outside target')
            require(all(x.denominator & (x.denominator - 1) == 0 for x in (lo, hi)),
                    f'{side}/{key}: endpoints are not dyadic rationals')
            intervals[side][key] = (a, b)
            if side in ('M', 'N'):
                require((reference / f'sage_geometry_run/triangulations/{side}_{key}.tri').is_file(),
                        f'{side}/{key}: resulting triangulation missing')

    require(bridge == geometry['exact_pd_bridge'], 'Bridge records disagree')
    for tag, component, threshold, allowed in (
            ('EK', 1, 16, range(-6, 8)), ('EJ', 0, 39, range(-27, 23))):
        entry = bridge[tag]
        require(entry['filled_PD_component'] == component, f'{tag}: wrong filled component')
        require(entry['exact_combinatorial_isomorphism'] is True and
                entry['cusp_map'] == [[1, 0], [0, 1]], f'{tag}: bridge record')
        require(entry['marked_triangulation_isosig'] == finite[tag]['marked_isosig'],
                f'{tag}: finite and geometric markings disagree')
        slopes = geometry['exteriors'][tag]['short_slopes']
        require(slopes['threshold'] == threshold, f'{tag}: slope threshold')
        pairs = slopes['all_short_slope_candidates']
        require(all(len(s) == 2 and all(type(x) is int for x in s) and
                    gcd(*s) == 1 for s in pairs), f'{tag}: nonprimitive candidate')
        integers = sorted({p*q for p, q in pairs if abs(q) == 1})
        require(integers == slopes['integer_candidates'] and set(integers) <= set(allowed),
                f'{tag}: integer candidate record')

    k, j = intervals['exteriors']['EK'], intervals['exteriors']['EJ']
    require(k[0] > Fraction(198, 25), 'K exterior lower bound')
    require(Fraction(3069, 500) < j[0] < j[1] < Fraction(307, 50), 'J exterior bounds')
    # The factors are positive; pi < 22/7. Squaring preserves the comparisons.
    fkp_k = Fraction(198, 25)**2 * (1 - Fraction(11, 28)**2)**3 - Fraction(307, 50)**2
    fkp_j = Fraction(3069, 500)**2 * (1 - Fraction(44, 273)**2)**3 - Fraction(59, 10)**2
    require(fkp_k > 0 and fkp_j > 0, 'FKP rational inequalities')
    require(all(intervals['M'][str(n)][0] > j[1] for n in (-6, -5, -4, -3, 4, 5, 6, 7)),
            'High-volume M bounds')
    small = (-1, 0, 1, 2, 3)
    require(all(intervals['M'][str(n)][1] < Fraction(59, 10) for n in small),
            'Small-volume M bounds')
    overlaps, gaps = [], []
    for n in small:
        a, b = intervals['M'][str(n)]
        for m in range(-27, 23):
            c, d = intervals['N'][str(m)]
            gap = max(a-d, c-b)
            if gap < 0:
                overlaps.append([n, m])
            else:
                gaps.append((gap, n, m))
    require(overlaps == [[0, 0]] and len(gaps) == 249, 'Finite rectangle comparison')
    minimum = min(gap for gap, _, _ in gaps)
    closest = [[n, m] for gap, n, m in gaps if gap == minimum]
    require(minimum == Fraction(837, 50000) and closest == [[3, 8]], 'Minimum gap')
    summary = geometry['summary']
    require(summary.get('all_geometry_checks_passed') is True,
            'Saved geometry run did not report completion')
    require(summary['overlapping_volume_pairs'] == overlaps and summary['disjoint_pairs'] == 249,
            'Stored geometric summary disagrees')
    require(Fraction(summary['minimum_rational_interval_gap']) == minimum and
            summary['closest_pair'] == [3, 8], 'Stored minimum disagrees')

    require(finite.get('all_checks_passed') is True, 'Peripheral run did not report completion')
    require(finite['target'] == 'PSL(2,7)' and finite['target_order'] == 168 and
            finite['automorphism_group_order'] == 336, 'Target record')
    require(finite['count_convention'] == 'Epi modulo target automorphisms; raw counts via free action',
            'Count convention')
    for tag, count in (('EK', 1), ('EJ', 0)):
        row = finite[tag]
        require(row['epimorphism_orbits'] == count and row['raw_epimorphisms'] == 336 * count,
                f'{tag}: count record')
        names = row['generators']
        require(isinstance(names, list) and len(names) > 0 and len(names) == len(set(names)) and
                all(len(s) == 1 and 'a' <= s <= 'z' for s in names), 'Generator encoding')
        alphabet = set(''.join(names) + ''.join(names).upper())
        require(isinstance(row['relators'], list) and len(row['relators']) > 0 and
                all(isinstance(word, str) and set(word) <= alphabet for word in
                    [*row['relators'], row['meridian_word'], row['longitude_word']]), 'Word encoding')
        require(len(row['representatives']) == count, f'{tag}: representative count')
        for rep in row['representatives']:
            require(len(rep['generator_images']) == len(names) and rep['meridian_order'] == 7 and
                    rep['longitude_power'] == 2, 'Peripheral image record')
    return {'status': 'PASS', 'scope': 'Exact consistency checks on supplied result records only',
            'native_verified_geometry_executed': False, 'native_gap_counts_executed': False,
            'volume_records_checked': 66, 'finite_presentations_checked': 2,
            'fkp_squared_differences': {'K': str(fkp_k), 'J': str(fkp_j)},
            'overlapping_pairs': overlaps, 'disjoint_pairs': len(gaps),
            'minimum_rational_interval_gap': str(minimum), 'closest_pairs': closest}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference-dir', type=Path, default=ROOT / 'reference_results')
    parser.add_argument('--intervals', type=Path, default=ROOT / 'expected_intervals.json')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    result = check(read_json(args.intervals), args.reference_dir)
    text = json.dumps(result, indent=2) + '\n'
    if args.output:
        with args.output.open('x') as stream:
            stream.write(text)
    print(text, end='')
    print('REFERENCE RESULT CONSISTENCY CHECKS PASSED (no native proof computations rerun)')


if __name__ == '__main__':
    main()
