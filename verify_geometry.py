#!/usr/bin/env python3
"""Reprove the geometric lemmas with the public verified SnapPy/Sage API.
Use certified intervals and exact rational comparisons for the proof bounds.
Run with Sage's Python (or Python in a Sage conda environment).
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path
from fractions import Fraction as F

from sage.all import RealIntervalField
from sage.version import version as sage_version
import snappy

ROOT = Path(__file__).resolve().parent
PRECISIONS = (100, 200, 400)
HIGH = (-6, -5, -4, -3, 4, 5, 6, 7)
SMALL = (-1, 0, 1, 2, 3)


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def rational(x):
    # Exact dyadic value of the outward-rounded MPFR endpoint, not a
    # decimal approximation or simplest rational of the floating number.
    return F(str(x.exact_rational()))


def endpoints(v):
    lo, hi = rational(v.lower()), rational(v.upper())
    require(lo <= hi, 'Invalid interval')
    return lo, hi


def expected_bounds(row):
    a, b, d = row
    return F(a, d), F(b, d)


def verify_volume(M, expected, label):
    """volume(verified=True) itself verifies hyperbolicity."""
    a, b = expected_bounds(expected)
    last = None
    for bits in PRECISIONS:
        try:
            v = M.volume(verified=True, bits_prec=bits)
            lo, hi = endpoints(v)
            require(0 < a < lo <= hi < b, f'{label}: enclosure outside expected interval')
            return {'bits_prec': bits, 'volume_rational_interval': expected,
                    'exact_verified_endpoints': [str(lo), str(hi)],
                    'volume_display': str(v)}
        except Exception as e:
            last = f'{type(e).__name__}: {e}'
    raise RuntimeError(f'{label}: no verified volume in expected interval: {last}')


def short_integer_slopes(E, threshold, allowed, label):
    """Certified superset; q=-1 is normalized by negating both entries."""
    for method in ('maximal', 'trigDependentTryCanonize', 'trigDependent'):
        for bits in PRECISIONS:
            try:
                slopes = E.short_slopes(length=threshold, method=method,
                                        verified=True, bits_prec=bits)
                require(len(slopes) == 1, 'Expected one cusp')
                pairs = [(int(p), int(q)) for p, q in slopes[0]]
                candidates = sorted({p*q for p,q in pairs if abs(q) == 1})
                require(set(candidates) <= set(allowed), 'Extra short integer slope')
                return {'threshold': threshold, 'method': method, 'bits_prec': bits,
                        'all_short_slope_candidates': pairs,
                        'integer_candidates': candidates}
            except Exception as e:
                print(f'RETRY {label} short_slopes {method} {bits}: {e}', flush=True)
    raise RuntimeError(f'{label}: could not certify the required cutoff')


def marked(M):
    return M.triangulation_isosig(decorated=True, ignore_orientation=False,
             ignore_cusp_ordering=False, ignore_curve_orientations=False)


def certified_filling(E, side, n, expected, out):
    """All candidates descend from the specified marked filling.
    Randomize and finite-vertex elimination are topological operations.
    No numerical volume equality is used to identify manifolds.
    """
    label = f'{side}_{n}'
    seed = 2026112200 + (0 if side == 'M' else 100) + n
    snappy.set_rand_seed(seed)
    M = E.copy()
    M.dehn_fill((n, 1))
    initial = marked(M)

    def attempt(A, history):
        if A.solution_type() != 'all tetrahedra positively oriented':
            return None  # heuristic filter only
        try:
            data = verify_volume(A, expected, label)
        except RuntimeError as e:
            print(f'RETRY {label} {history}: {e}', flush=True)
            return None
        A.save(str(out / (label + '.tri')))
        data.update({'initial_marked_isosig': initial, 'seed': seed,
                     'final_marked_isosig': marked(A), 'construction': history})
        return data

    for i in range(30):
        result = attempt(M, {'route': 'randomize_original', 'iterations': i})
        if result is not None:
            return result
        M.randomize()
    for i in range(150):
        try:
            closed = M.filled_triangulation()
            closed_sig = closed.triangulation_isosig(decorated=False)
            A = closed.with_hyperbolic_structure()
        except Exception as e:
            print(f'RETRY {label} closed conversion: {e}', flush=True)
            M.randomize()
            continue
        for j in range(15):
            result = attempt(A, {'route': 'closed_then_remove_finite_vertices',
                                 'original_randomizations': 30+i,
                                 'new_randomizations': j,
                                 'closed_isosig': closed_sig})
            if result is not None:
                return result
            A.randomize()
        M.randomize()
    raise RuntimeError(f'{label}: verification failed; not a nonhyperbolicity proof')


def check_inequalities(data):
    k = expected_bounds(data['exteriors']['EK']['volume_rational_interval'])
    j = expected_bounds(data['exteriors']['EJ']['volume_rational_interval'])
    M = {int(n): expected_bounds(d['volume_rational_interval']) for n,d in data['M'].items()}
    N = {int(n): expected_bounds(d['volume_rational_interval']) for n,d in data['N'].items()}
    require(set(M) == set(range(-6,8)) and set(N) == set(range(-27,23)), 'Missing fillings')
    require(k[0] > F(198,25) and F(3069,500) < j[0] < j[1] < F(307,50), 'Exterior bounds')
    # pi < 22/7; squaring positive quantities removes the 3/2 exponent.
    require(F(198,25)**2*(1-(F(44,7)/16)**2)**3 > F(307,50)**2, 'FKP K')
    require(F(3069,500)**2*(1-(F(44,7)/39)**2)**3 > F(59,10)**2, 'FKP J')
    require(all(M[n][0] > j[1] for n in HIGH), 'High M bounds')
    require(all(M[n][1] < F(59,10) for n in SMALL), 'Small M bounds')
    overlaps = []
    gaps = []
    for n in SMALL:
        for m in range(-27,23):
            a,b = M[n]; c,d = N[m]
            gap = max(c-b, a-d)
            if gap < 0:
                overlaps.append([n,m])
            else:
                gaps.append((gap,n,m))
    require(overlaps == [[0,0]], f'Unexpected interval overlap: {overlaps}')
    gap,n,m = min(gaps)
    require(gap > F(16,1000), 'Unexpected minimum gap')
    return {'overlapping_volume_pairs': overlaps, 'disjoint_pairs': len(gaps),
            'minimum_rational_interval_gap': str(gap), 'closest_pair': [n,m],
            'all_geometry_checks_passed': True,
            'finite_group_obstruction_still_needed_for_M_minus2': True}


def main():
    if not __debug__:
        raise RuntimeError('Do not use optimized Python (-O): bridge uses assertions.')
    ap = argparse.ArgumentParser()
    ap.add_argument('--output-dir', type=Path, default=Path('sage_geometry_run'))
    args = ap.parse_args()
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    tri = out/'triangulations'; tri.mkdir()
    print('SageMath:', sage_version, 'SnapPy:', snappy.__version__, flush=True)
    require(snappy.__version__ == '3.3.2', 'Use audited SnapPy 3.3.2')
    # Smoke test that SnapPy is running in an actual verified Sage environment.
    v = snappy.Manifold('m004').volume(verified=True, bits_prec=100)
    require(isinstance(v, type(RealIntervalField(100)(0))), 'No Sage real intervals')
    print('Verified Sage/SnapPy smoke test passed', flush=True)
    # Rerun the original exact combinatorial PD-to-exterior bridge.
    subprocess.run([sys.executable, str(ROOT/'exact_pd_bridge.py'),
                    '--source-dir', str(ROOT/'inputs'),
                    '--output-dir', str(out/'exact_bridge')], check=True)
    bridge = json.loads((out/'exact_bridge'/'exact_pd_bridge.json').read_text())
    require(set(bridge) == {'EK','EJ'} and all(d['exact_combinatorial_isomorphism'] and
            d['cusp_map'] == [[1,0],[0,1]] for d in bridge.values()), 'Peripheral bridge')
    expected = json.loads((ROOT/'expected_intervals.json').read_text())
    data = {'versions': {'sage': str(sage_version), 'snappy': snappy.__version__},
            'exact_pd_bridge': bridge, 'exteriors': {}, 'M': {}, 'N': {}}
    result_file = out/'sage_geometry.json'
    def save():
        result_file.write_text(json.dumps(data, indent=2)+'\n')
    for tag,fn,threshold,allowed,side,indices in (
        ('EK','Livingston_EK.tri',16,range(-6,8),'M',range(-6,8)),
        ('EJ','Livingston_EJ.tri',39,range(-27,23),'N',range(-27,23))):
        E = snappy.Manifold(str(ROOT/'inputs'/fn))
        require(E.num_cusps() == 1, 'Expected one-cusped exterior')
        require(marked(E) == bridge[tag]['marked_triangulation_isosig'], 'Exterior marking')
        d = verify_volume(E, expected['exteriors'][tag]['volume_rational_interval'], tag)
        d['short_slopes'] = short_integer_slopes(E, threshold, allowed, tag)
        data['exteriors'][tag] = d; save()
        print('PASS',tag,d['volume_display'],d['short_slopes']['integer_candidates'],flush=True)
        for n in indices:
            d = certified_filling(E,side,n,expected[f'{side}_volume_intervals'][str(n)],tri)
            data[side][str(n)] = d; save()
            print('PASS',side,n,d['volume_display'],flush=True)
    data['summary'] = check_inequalities(data); save()
    print(json.dumps(data['summary'],indent=2),flush=True)
    print('ALL SAGE/SNAPPY GEOMETRY CHECKS PASSED',flush=True)

if __name__ == '__main__':
    main()
