#!/usr/bin/env python3
"""Check the supplied human Figure 1 transcription by exact topology.

This is not automatic image recognition. Numerical geometry is never an
acceptance test. Run with ordinary Python and SnapPy 3.3.2, without -O.
"""
if not __debug__:
    raise RuntimeError('Run without -O or PYTHONOPTIMIZE: proof checks must remain enabled.')

import argparse
import ast
import hashlib
import json
from pathlib import Path
import random
import sys

import snappy

HERE = Path(__file__).resolve().parent
SEED = 20261202
EXPECTED = {'cusp_images': [1, 0],
            'cusp_maps': [[[1, 0], [0, 1]], [[1, 0], [0, 1]]],
            'extends_to_link': True}


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def computational_PD():
    """Read the literal PD from the main bridge without running that script."""
    tree = ast.parse((HERE.parent / 'exact_pd_bridge.py').read_text())
    values = [ast.literal_eval(node.value) for node in tree.body
              if isinstance(node, ast.Assign)
              and any(isinstance(t, ast.Name) and t.id == 'PD' for t in node.targets)]
    require(len(values) == 1, 'Expected one literal PD in exact_pd_bridge.py')
    return [list(crossing) for crossing in values[0]]


def PD_from_transcription(data):
    signs, words = data['signs'], data['words']
    require(len(signs) == 18 and all(type(s) is int and s in (-1, 1) for s in signs),
            'Invalid crossing signs')
    require(len(words) == 2 and all(words), 'Expected two nonempty component words')
    half, offset = {}, 0
    for word in words:
        for k, visit in enumerate(word):
            c, kind = visit['crossing'], visit['over_under']
            require(type(c) is int and 0 <= c < len(signs) and kind in ('O', 'U'),
                    'Invalid crossing visit')
            require(visit['sign'] == signs[c], 'Inconsistent sign at a visit')
            require((c, kind) not in half, 'Repeated over/under crossing visit')
            half[c, kind] = (offset + k, offset + (k + 1) % len(word))
        offset += len(word)
    require(set(half) == {(c, kind) for c in range(len(signs)) for kind in ('O', 'U')},
            'Each crossing must be visited exactly once over and once under')
    if 'tangent_vectors' in data:
        require(len(data['tangent_vectors']) == len(signs), 'Missing tangent vectors')
        for sign, ((a, b), (c, d)) in zip(signs, data['tangent_vectors']):
            require(sign * (a * d - b * c) > 0, 'Tangent determinant sign mismatch')
    result = []
    for c, sign in enumerate(signs):
        ui, uo = half[c, 'U']
        oi, oo = half[c, 'O']
        result.append([ui, oo, uo, oi] if sign == 1 else [ui, oi, uo, oo])
    require(result == data['pd'], 'Derived PD differs from the recorded transcription PD')
    return result


def check_link(data, pd):
    link = snappy.Link(pd)
    require([c.sign for c in link.crossings] == data['signs'], 'PD crossing signs disagree')
    sizes = [len(c) for c in link.link_components]
    require(sizes == data['component_sizes'], 'Component sizes or ordering disagree')
    offset = 0
    for component, size in zip(link.link_components, sizes):
        labels = [int(visit.strand_label()) for visit in component]
        require(set(labels) == set(range(offset, offset + size)), 'Component labels disagree')
        require(all(labels[(k + 1) % size] == offset + (labels[k] - offset + 1) % size
                    for k in range(size)), 'Component direction disagrees with Gauss word')
        offset += size
    matrix = [[int(x) for x in row] for row in link.linking_matrix()]
    require(matrix == [[0, 1], [1, 0]] and data['linking_number'] == 1,
            'Expected oriented linking number +1')
    self_crossings = [[c for c in link.crossings
                       if c.strand_components[0] == i and c.strand_components[1] == i]
                      for i in range(2)]
    writhes = [sum(c.sign for c in crossings) for crossings in self_crossings]
    require(writhes == data['self_writhes'] == [0, 0], 'Expected zero self-writhes')
    require(not self_crossings[1], 'The ellipse should have no self-crossings')
    long_component = link.sublink(0)
    long_component.simplify('basic')  # Only Reidemeister I and II moves.
    require(len(long_component.crossings) == 0
            and long_component.unlinked_unknot_components == 1,
            'Long component did not reduce to a single unknot')
    return link, {'component_sizes': sizes, 'component_directions_checked': True,
                  'self_writhes': writhes, 'linking_matrix': matrix,
                  'long_component_basic_unknot_check': True,
                  'ellipse_has_no_self_crossings': True}


def iso_data(iso):
    return {'cusp_images': list(iso.cusp_images()),
            'cusp_maps': [[list(map(int, row)) for row in matrix]
                          for matrix in iso.cusp_maps()],
            'extends_to_link': bool(iso.extends_to_link())}


def exact_bridge(A, B):
    """Find a common marked triangulation by alternating Pachner moves."""
    snappy.set_rand_seed(SEED)
    random.seed(SEED)
    seen = {}
    counts = {'first': 0, 'last': 0}
    for iteration in range(1000):
        for tag, T in [('first', A), ('last', B)]:
            signature = T.triangulation_isosig(decorated=False, ignore_orientation=False)
            if signature in seen and seen[signature][0] != tag:
                old_tag, other, old_count = seen[signature]
                X, Y = (T, other) if tag == 'first' else (other, T)
                isos = [iso_data(f) for f in X.isomorphisms_to(Y)]
                if EXPECTED in isos:
                    selected_counts = {tag: counts[tag], old_tag: old_count}
                    return X, Y, {'method': 'alternating randomize; exact isomorphisms_to acceptance',
                                  'seed': SEED, 'search_iteration': iteration,
                                  'selected_randomization_counts': selected_counts,
                                  'oriented_undecorated_isosig': signature,
                                  'all_combinatorial_isomorphisms': isos,
                                  'accepted': EXPECTED}
            seen[signature] = (tag, T.copy(), counts[tag])
            T.randomize()
            counts[tag] += 1
    raise RuntimeError('No exact peripheral-preserving bridge found within the search limit')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True,
                        help='Fresh directory for triangulations and result JSON')
    parser.add_argument('--source-pdf', type=Path,
                        help='Optional original scan; checks its SHA-256 only, not its visual contents')
    args = parser.parse_args()
    require(snappy.__version__ == '3.3.2', 'Use the audited SnapPy version 3.3.2')
    transcription_file = HERE / 'figure_transcription.json'
    data = json.loads(transcription_file.read_text())
    require(data['format_version'] == 1 and data['expected_correspondence'] == EXPECTED,
            'Unexpected transcription format or required peripheral map')
    # Source-image files are not distributed in the public supplement.
    # Check any locally supplied original assets, and report absent ones explicitly.
    asset_checks = {}
    for filename, asset in data['assets'].items():
        require(Path(filename).name == filename, 'Asset name must be a local filename')
        path = HERE / filename
        if path.exists():
            require(sha256(path) == asset['sha256'], 'Asset checksum mismatch: ' + filename)
            asset_checks[filename] = 'PASS'
        else:
            asset_checks[filename] = 'NOT_SUPPLIED'
    print('Source-image asset checks: ' + json.dumps(asset_checks, sort_keys=True), flush=True)
    source_check = {'performed': args.source_pdf is not None,
                    'expected_sha256': data['source']['source_pdf_sha256']}
    if args.source_pdf is not None:
        source_check['actual_sha256'] = sha256(args.source_pdf)
        require(source_check['actual_sha256'] == source_check['expected_sha256'],
                'Original source PDF checksum mismatch')
    args.output_dir.mkdir(parents=True, exist_ok=False)
    diagrams, links, checks = data['diagrams'], {}, {}
    require(set(diagrams) == {'first', 'last'}, 'Expected first and last diagrams')
    for name in ('first', 'last'):
        pd = PD_from_transcription(diagrams[name])
        if name == 'first':
            require(pd == computational_PD(), 'First visual PD differs from the main computational PD')
        links[name], checks[name] = check_link(diagrams[name], pd)
        print('PASS', name, 'signed Gauss word, PD, component directions, writhes and unknots', flush=True)
    snappy.set_rand_seed(SEED)
    random.seed(SEED)
    A, B = [links[name].exterior() for name in ('first', 'last')]
    for name, T in [('first', A), ('last', B)]:
        require(T.is_orientable() and T.num_cusps() == 2
                and all(c['complete?'] for c in T.cusp_info()), 'Expected a complete two-cusp exterior')
        T.save(str(args.output_dir / (name + '_from_PD.tri')))
    A, B, bridge = exact_bridge(A, B)
    for name, T in [('first', A), ('last', B)]:
        T.save(str(args.output_dir / (name + '_bridge.tri')))
    # Read saved face-pairing/peripheral data back and check the exact map again.
    reread = [snappy.Manifold(str(args.output_dir / (name + '_bridge.tri')))
              for name in ('first', 'last')]
    require(EXPECTED in [iso_data(f) for f in reread[0].isomorphisms_to(reread[1])],
            'Saved triangulations do not reproduce the required exact map')
    determinants = [m[0][0] * m[1][1] - m[0][1] * m[1][0] for m in EXPECTED['cusp_maps']]
    require(determinants == [1, 1], 'Boundary orientation must be preserved')
    bridge.update({'saved_triangulations_rechecked': True,
                   'common_tetrahedron_counts': [A.num_tetrahedra(), B.num_tetrahedra()],
                   'peripheral_determinants': determinants,
                   'orientation': 'preserving: boundary-basis determinants are +1',
                   'meaning': 'first long K -> last dotted ellipse; first dotted ellipse -> last long J; meridians and preferred longitudes preserved'})
    result = {'status': 'ALL DIAGRAM CHECKS PASSED', 'snappy_version': snappy.__version__,
              'python_version': sys.version.split()[0],
              'scope': 'Exact checks on a human-reviewed transcription; no automated image recognition',
              'transcription_sha256': sha256(transcription_file),
              'source_image_asset_checks': asset_checks,
              'source_pdf_hash_check': source_check,
              'first_PD_matches_main_computational_PD': True,
              'diagram_checks': checks, 'first_to_last': bridge}
    (args.output_dir / 'diagram_result.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(bridge, indent=2), flush=True)
    print('ALL DIAGRAM CHECKS PASSED', flush=True)


if __name__ == '__main__':
    main()
