#!/usr/bin/env python3
"""Run the native Sage/SnapPy/GAP checks in a new directory.

Invoke with the Sage-enabled Python interpreter. A successful saved-record
check alone never produces the final native-verification success message.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
SOURCE_FILES = ('exact_pd_bridge.py', 'verify_geometry.py', 'verify_peripheral_sage.py',
                'check_reference_results.py', 'run_all.py', 'expected_intervals.json',
                'diagram/verify_diagram.py', 'diagram/figure_transcription.json',
                'inputs/Livingston_EK.tri', 'inputs/Livingston_EJ.tri')


def hashes():
    return {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
            for name in SOURCE_FILES}


def main():
    if not __debug__:
        raise RuntimeError('Do not use -O or PYTHONOPTIMIZE for proof computations.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    initial_hashes = hashes()
    state = {'status': 'RUNNING', 'started_utc': datetime.now(timezone.utc).isoformat(),
             'source_sha256': initial_hashes, 'completed_steps': [],
             'native_geometry_completed': False, 'native_finite_completed': False}

    def save():
        (out / 'run_status.json').write_text(json.dumps(state, indent=2) + '\n')

    def run(step, command, log_name):
        state['current_step'] = step
        save()
        print('RUN', step, flush=True)
        with (out / log_name).open('x') as log:
            process = subprocess.Popen([str(x) for x in command], cwd=ROOT,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                       text=True)
            for line in process.stdout:
                log.write(line)
                log.flush()
                print(line, end='', flush=True)
            code = process.wait()
        if code != 0:
            raise RuntimeError(f'{step} exited with status {code}; see {log_name}')
        state['completed_steps'].append(step)
        save()

    save()
    try:
        environment_code = '''import json, platform, sys
from pathlib import Path
from sage.version import version
from sage.libs.gap.libgap import libgap
import snappy
import spherogram
data = {'python': platform.python_version(), 'platform': platform.platform(),
        'sage': str(version), 'snappy': snappy.__version__,
        'spherogram': spherogram.__version__,
        'gap': str(libgap.eval('GAPInfo.Version'))}
Path(sys.argv[1]).write_text(json.dumps(data, indent=2) + '\\n')
print(json.dumps(data, indent=2))
'''
        run('environment', [sys.executable, '-c', environment_code, out / 'environment.json'],
            'environment.log')
        run('diagram', [sys.executable, ROOT / 'diagram/verify_diagram.py',
                        '--output-dir', out / 'diagram'], 'diagram.log')
        run('geometry', [sys.executable, ROOT / 'verify_geometry.py',
                         '--output-dir', out / 'sage_geometry_run'], 'sage_geometry.log')
        state['native_geometry_completed'] = True
        run('peripheral_quotients', [sys.executable, ROOT / 'verify_peripheral_sage.py',
                                '--output-file', out / 'sage_peripheral_results.json'],
            'sage_peripheral.log')
        state['native_finite_completed'] = True
        run('record_consistency', [sys.executable, ROOT / 'check_reference_results.py',
                                   '--reference-dir', out,
                                   '--output', out / 'record_consistency.json'],
            'record_consistency.log')
        if hashes() != initial_hashes:
            raise RuntimeError('A proof script or input changed during this run.')
        state.update(status='PASS', finished_utc=datetime.now(timezone.utc).isoformat())
        save()
    except Exception as error:
        state.update(status='FAIL', error=f'{type(error).__name__}: {error}',
                     finished_utc=datetime.now(timezone.utc).isoformat())
        save()
        print('NATIVE VERIFICATION DID NOT COMPLETE:', error, file=sys.stderr)
        return 1
    print('ALL NATIVE VERIFICATION STEPS PASSED', flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
