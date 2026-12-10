#!/usr/bin/env python3
"""Check the PSL(2,7) peripheral obstruction on the marked exteriors.
Run with Sage-enabled Python and SnapPy 3.3.2. No Dehn fillings are needed.
"""
import argparse
import json
from pathlib import Path

import snappy
from sage.all import FreeGroup, PSL
from sage.env import SAGE_VERSION
from sage.libs.gap.libgap import libgap

if not __debug__:
    raise RuntimeError('Run without -O or PYTHONOPTIMIZE.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input-dir', type=Path,
                        default=Path(__file__).resolve().parent / 'inputs')
    parser.add_argument('--output-file', type=Path,
                        default=Path('sage_peripheral_results.json'))
    args = parser.parse_args()
    if args.output_file.exists():
        raise FileExistsError(f'Choose a new output file: {args.output_file}')
    if snappy.__version__ != '3.3.2':
        raise RuntimeError('Use SnapPy 3.3.2.')
    Q = PSL(2, 7)
    assert int(Q.order()) == 168
    aut_order = int(libgap.Size(libgap.AutomorphismGroup(Q)))
    assert aut_order == 336
    print('SageMath:', SAGE_VERSION, 'SnapPy:', snappy.__version__, flush=True)
    print('Target order:', Q.order(), 'Aut order:', aut_order, flush=True)
    result = {'sage': SAGE_VERSION, 'snappy': snappy.__version__,
              'target': 'PSL(2,7)', 'target_order': 168,
              'automorphism_group_order': aut_order,
              'count_convention': 'Epi modulo target automorphisms; raw counts via free action'}

    for tag, filename, expected in [
        ('EK', 'Livingston_EK.tri', 'jLLLLQQccfhhfgiiilnawgsobjk_BbaB'),
        ('EJ', 'Livingston_EJ.tri', 'hvLAQkcdegffggorwtaxaj_abBd'),
    ]:
        E = snappy.Manifold(str(args.input_dir / filename))
        sig = E.triangulation_isosig(decorated=True, ignore_orientation=False,
                 ignore_cusp_ordering=False, ignore_curve_orientations=False)
        assert sig == expected, (tag, sig, expected)
        assert E.num_cusps() == 1
        assert E.cusp_info('complete?') == [True]

        G = E.fundamental_group()
        names = list(G.generators())
        relators = list(G.relators())
        [(mu_word, lam_word)] = G.peripheral_curves()
        assert all(len(s) == 1 and s.islower() for s in names)
        code = {s: i + 1 for i, s in enumerate(names)}
        code.update({s.upper(): -(i + 1) for i, s in enumerate(names)})
        F = FreeGroup(names=tuple(names))

        def indices(word):
            return [code[c] for c in word]

        H = F / [F(indices(w)) for w in relators]
        mu, lam = H(indices(mu_word)), H(indices(lam_word))
        epis = H.epimorphisms(Q)
        assert len(epis) == (1 if tag == 'EK' else 0), (tag, len(epis))
        print(f'{tag}: epimorphism orbits = {len(epis)}, '
              f'raw epimorphisms = {aut_order * len(epis)}', flush=True)
        row = {'marked_isosig': sig, 'generators': names, 'relators': relators,
               'meridian_word': mu_word, 'longitude_word': lam_word,
               'epimorphism_orbits': len(epis),
               'raw_epimorphisms': aut_order * len(epis), 'representatives': []}
        for rho in epis:
            g, h = rho(mu), rho(lam)
            assert g * h == h * g
            assert int(g.order()) == 7
            assert h == g**2
            print('  meridian order = 7; longitude = meridian^2: PASS', flush=True)
            row['representatives'].append({
                'generator_images': [str(rho(x)) for x in H.gens()],
                'meridian_image': str(g), 'longitude_image': str(h),
                'meridian_order': int(g.order()), 'longitude_power': 2})
        result[tag] = row

    result['all_checks_passed'] = True
    with args.output_file.open('x', encoding='utf-8') as f:
        json.dump(result, f, indent=2)
        f.write('\n')
    print('ALL PERIPHERAL PSL(2,7) CHECKS PASSED', flush=True)


if __name__ == '__main__':
    main()
