#!/usr/bin/env python3
"""Check the human transcription of the first diagram of Figure 1.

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
import sys

HERE = Path(__file__).resolve().parent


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
    import snappy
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


def main():
    import snappy
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True,
                        help='Fresh directory for the result JSON and exterior triangulation')
    parser.add_argument('--source-pdf', type=Path,
                        help='Optional original scan; checks its SHA-256 only, not its visual contents')
    args = parser.parse_args()
    require(snappy.__version__ == '3.3.2', 'Use the audited SnapPy version 3.3.2')
    transcription_file = HERE / 'figure_transcription.json'
    data = json.loads(transcription_file.read_text())
    require(data['format_version'] == 2 and set(data['diagrams']) == {'first'},
            'Expected only the first diagram transcription')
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
    first = data['diagrams']['first']
    require(first['component_sizes'] == [26, 10], 'Expected the fixed ordered components')
    require(first['component_roles'] == [
        {'index': 0, 'role': 'attaching component', 'name': 'K'},
        {'index': 1, 'role': 'dotted component', 'name': 'ellipse'}],
        'Unexpected recorded component roles')
    pd = PD_from_transcription(first)
    require(pd == computational_PD(), 'First visual PD differs from the main computational PD')
    link, checks = check_link(first, pd)
    print('PASS first signed Gauss word, PD, component directions, writhes and unknots', flush=True)
    X = link.exterior()
    require(X.is_orientable() and X.num_cusps() == 2
            and all(c['complete?'] for c in X.cusp_info()), 'Expected a complete two-cusp exterior')
    args.output_dir.mkdir(parents=True, exist_ok=False)
    X.save(str(args.output_dir / 'first_from_PD.tri'))
    result = {'status': 'ALL DIAGRAM CHECKS PASSED', 'snappy_version': snappy.__version__,
              'python_version': sys.version.split()[0],
              'scope': 'Combinatorial checks conditional on the human transcription of the first diagram; no automated image recognition',
              'transcription_sha256': sha256(transcription_file),
              'source_image_asset_checks': asset_checks,
              'source_pdf_hash_check': source_check,
              'first_PD_matches_main_computational_PD': True,
              'diagram_checks': {'first': checks}}
    (args.output_dir / 'diagram_result.json').write_text(json.dumps(result, indent=2) + '\n')
    print('ALL DIAGRAM CHECKS PASSED', flush=True)


if __name__ == '__main__':
    main()
