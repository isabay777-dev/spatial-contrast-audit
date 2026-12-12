"""Rebuild the benchmark offline from a local, authorized study export."""
import argparse
import csv
import gzip
import hashlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
PANELS = {
    'Atlas': 'data/atlas/panel.tsv',
    'ERC': 'derived/ERC.tsv',
    'Front': 'derived/Front.tsv',
    'HAB': 'data/brain/HAB.tsv',
    'HD10x': 'derived/HD10x.tsv',
    'HYP': 'derived/HYP.tsv',
    'ITC': 'data/brain/AD.tsv',
    'LBD': 'derived/LBD.tsv',
    'LC': 'derived/LC.tsv',
    'MS': 'derived/MS.tsv',
    'MTG': 'data/brain/MTG.tsv',
    'Sweep': 'data/atlas/panel_sweep.tsv',
}


def manifest(name):
    rows = {}
    for line in (HERE / (name + '.sha256')).read_text().splitlines():
        h, raw = line.split('  ', 1)
        rel = Path(raw)
        if rel.is_absolute() or '..' in rel.parts or rel in rows:
            raise ValueError(f'Invalid relative entry in {name}')
        rows[rel] = h
    return rows


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for data in iter(lambda: stream.read(1 << 20), b''):
            h.update(data)
    return h.hexdigest()


def check(path, expected):
    if not path.is_file() or digest(path) != expected:
        raise ValueError(f'Missing or changed file: {path}')


def stage(root, rel, target, sha):
    file = (root / rel).resolve()
    if not file.is_relative_to(root):
        raise ValueError(f'Input outside the selected directory: {rel}')
    check(file, sha)
    target.parent.mkdir(parents=True, exist_ok=True)
    with file.open('rb') as source, target.open('xb') as output:
        shutil.copyfileobj(source, output, 1 << 20)
    check(target, sha)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True, help='Root of the sealed study tree')
    parser.add_argument('--output', type=Path, required=True, help='New private directory outside this repository')
    args = parser.parse_args()
    if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
        parser.error('Assertions must remain enabled')
    src, dst = args.inputs.resolve(), args.output.resolve()
    if not src.is_dir() or dst.exists() or dst.is_relative_to(HERE.parent):
        parser.error('Supply an existing input directory and an unused external output directory')
    import numpy as np
    start = time.monotonic()
    print('Python', sys.version.split()[0], 'NumPy', np.__version__, flush=True)
    work = dst / 'v2'
    os.umask(0o077)
    dst.mkdir()
    for name in ['results', 'audit', 'logs', 'expanded/results', 'expanded/logs', 'density/results']:
        (work / name).mkdir(parents=True, exist_ok=True)
    for p, h in manifest('programs').items():
        target = dst / 'scripts' / p if p.name == 'runtime.sh' else work / p
        stage(HERE, p, target, h)
    for p, h in manifest('inputs').items():
        if 'scripts' in p.parts or p.suffix not in ('.md', '.tsv', '.gz', '.sha256', '.txt', '.json'):
            raise ValueError(f'Unexpected input: {p}')
        stage(src, p, dst / p, h)
    print('Program and external input hashes verified.', flush=True)
    expected = manifest('expected')
    locks = manifest('checks')
    log = work / 'logs' / 'rebuild.log'
    env = dict(os.environ, PYTHON=sys.executable, PYTHONPATH='', PYTHONNOUSERSITE='1')

    def run(script, *args):
        command = ['sh', '../scripts/runtime.sh', f'scripts/{script}.py', *args]
        print(f'{time.monotonic() - start:.1f}s', script, *args, flush=True)
        with log.open('a') as fp:
            subprocess.run(command, cwd=work, env=env, check=True, stdout=fp, stderr=subprocess.STDOUT)

    def confirm(key):
        p = Path('v2') / key
        check(dst / p, locks[p])

    run('additions', 'fit')
    for f in ('checkpoint.json', 'tuning.tsv', 'additional.json'):
        p = Path('v2/results') / f
        check(dst / p, expected[p])
    for script in ('score', 'metrics', 'verify'):
        run(script, 'test', 'pilot', 'transfer')
    for role in sorted([*PANELS, 'SQ10x']):
        if role == 'SQ10x':
            with gzip.open(work / 'data/cellx/TenX_Brain_panel.tsv.gz', 'rt') as fp:
                section = next(csv.DictReader(fp, delimiter='\t'))['section']
            run('square', role, section)
            confirm(f'design/{role}.sha256')
            run('square', role, 'score')
        else:
            run('lockdata', role, PANELS[role])
            confirm(f'design/{role}.sha256')
            run('score', role)
        run('metrics', role)
        run('verify', role)
    run('expand', 'prepare', 'fit')
    confirm('expanded/design/locked.sha256')
    confirm('expanded/design/fitted.sha256')
    for role in ('Sweep', 'Atlas'):
        run('expand', role)
        run('metrics', 'Big' + role)
        run('verify', 'Big' + role)
        run('compare_fits', role)
        run('area', role, 'Big' + role)
    run('used')
    run('dense', 'prepare', 'fit')
    confirm('density/design/locked.sha256')
    confirm('density/design/fitted.sha256')
    run('dense', 'score', 'remaining')
    for script in ('metrics', 'verify', 'area'):
        run(script, 'DenseAtlas')
    run('populations', 'Atlas')
    run('crossed', 'Sweep', 'Atlas')
    run('control', 'original', 'expanded')
    run('response_audit', *sorted(PANELS))
    run('table')
    run('viewer')
    for p, h in locks.items():
        check(dst / p, h)
    with (dst / 'verification.tsv').open('x') as fp:
        print('path', 'expected', 'actual', 'match', sep='\t', file=fp)
        failures = []
        for p, h in expected.items():
            actual = digest(dst / p)
            print(p, h, actual, int(h == actual), sep='\t', file=fp)
            if h != actual:
                failures.append(p)
    if failures:
        raise ValueError(f'{len(failures)} hash differences. Inspect verification.tsv')
    print(f'PASS {len(expected)} numerical hashes and {len(locks)} design/presentation checks '
          f'in {time.monotonic() - start:.1f} seconds.')


if __name__ == '__main__':
    main()
