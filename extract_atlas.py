"""Recreate the GSE313918 panel from local GEO metadata and verified HESRT archives."""
import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tarfile

import h5py
import numpy as np

CATALOG_SHA = '1f4a53871f52ab112e0120563ae4f3b682774ed51c8818a94b7c9aca4d150094'
PANEL_SHA = '817c2c4e1a3651908bedce8ca65e23772af5b52883a3f02c20a39df247f2b180'
SERIES = 'GSE313918'
GENES = 'MBP PLP1 MOBP SNAP25 SYT1 SYP GFAP AQP4 SLC1A3 GAD1 GAD2 SLC6A1'.split()
IDS = ('ENSG00000197971 ENSG00000123560 ENSG00000168314 ENSG00000132639 '
       'ENSG00000067715 ENSG00000102003 ENSG00000131095 ENSG00000171885 '
       'ENSG00000079215 ENSG00000128683 ENSG00000136750 ENSG00000157103').split()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def catalogue(path, samples):
    raw = path.read_bytes()
    require(digest(raw) == CATALOG_SHA, 'Expected the pinned HESRT v1.7 catalogue.')
    rows = [r for r in csv.DictReader(io.StringIO(raw.decode('utf-8'))) if r['gse_id'] == SERIES]
    entries = {r['gsm_id']: r for r in rows}
    require(len(entries) == len(rows) == 246, 'Incorrect catalogue membership.')
    blocks = set()
    seen = set()
    for record in samples.read_text(encoding='utf-8').split('^SAMPLE = ')[1:]:
        key = record.splitlines()[0]
        require(key in entries and key not in seen, 'Unexpected or duplicate GEO accession.')
        seen.add(key)
        row = entries[key]
        def field(label):
            values = re.findall(r'^!Sample_characteristics_ch1 = ' + label + r': (.+)$', record, re.M)
            require(len(values) == 1, 'Missing or ambiguous GEO characteristic.')
            return values[0]
        donor = field('donor id')
        require(donor == row['donor_id'] and field('tissue') == row['tissue'], 'GEO mismatch.')
        blocks.add(field('sample id'))
        row['group'] = 'ALS_' + digest((SERIES+'|'+donor).encode())[:12]
        files = re.findall(r'^!Sample_supplementary_file_\d+ = (.+)$', record, re.M)
        row['assets'] = {u.rsplit('/', 1)[-1] for u in files}
        require(re.fullmatch(r'GSM[0-9]+', key) and row['archive_path'] ==
                f'releases/2026-09-17/samples/{SERIES}/{key}.tar.zst', 'Unexpected archive path.')
    require(len(seen) == 246 and len(blocks) == 64 and len({r['group'] for r in rows}) == 45,
            'Incomplete section, block or donor mapping.')
    return [entries[k] for k in sorted(entries)]


def read_archive(directory, row):
    path = directory / (row['gsm_id']+'.tar.zst')
    require(path.is_file() and path.stat().st_size == int(row['archive_bytes']), 'Missing or incomplete archive.')
    data = path.read_bytes()
    require(digest(data) == row['archive_sha256'], 'Archive checksum mismatch.')
    # Only decompress a pinned byte stream. Never unpack a member path to disk.
    unpacked = subprocess.run(['zstd', '-dc'], input=data, stdout=subprocess.PIPE, check=True).stdout
    members = {}
    names = set()
    with tarfile.open(fileobj=io.BytesIO(unpacked), mode='r:') as archive:
        for item in archive:
            require(item.isfile() and item.name not in names, 'Invalid archive member.')
            names.add(item.name)
            if item.name in ('spatial.h5ad', 'provenance.json'):
                members[item.name] = archive.extractfile(item).read()
    require(len(names) == int(row['member_count']) and len(members) == 2, 'Missing members.')
    info = json.loads(members['provenance.json'])
    matrix = members['spatial.h5ad']
    require(info['sample_id'] == row['gsm_id'] and info['gse_id'] == SERIES, 'Incorrect provenance.')
    require(digest(matrix) == row['expression_sha256'] == info['outputs']['spatial.h5ad']['sha256'],
            'Expression checksum mismatch.')
    expression, = info['assets']['expression']
    positions, = [v for v in info['assets']['coordinates'] if 'tissue_positions' in v['archive_member']]
    for asset in (expression, positions):
        require(asset['source_sample_id'] == row['gsm_id'] and
                Path(asset['source_path']).name in row['assets'], 'GEO source mismatch.')
    return matrix


def decode(field):
    if isinstance(field, h5py.Dataset):
        return field[:]
    codes = field['codes'][:]
    labels = field['categories'][:]
    require(codes.min() >= 0 and codes.max() < len(labels), 'Missing feature label.')
    return labels[codes]


def counts(row, matrix):
    n, features = int(row['n_obs']), 36601
    with h5py.File(io.BytesIO(matrix), 'r') as file:
        x = file['X']
        require(x.attrs['encoding-type'] == 'csr_matrix' and tuple(x.attrs['shape']) == (n, features),
                'Unexpected matrix layout.')
        names, ids, kinds = [decode(file['var/'+v]) for v in ('gene_name','gene_ids','feature_types')]
        require(len(names) == len(ids) == len(kinds) == features and np.all(kinds == b'Gene Expression'),
                'Unexpected feature dictionary.')
        lookup = np.full(features, -1, dtype=np.int8)
        for j, (gene, gene_id) in enumerate(zip(GENES, IDS)):
            a, b = np.flatnonzero(names == gene.encode()), np.flatnonzero(ids == gene_id.encode())
            require(len(a) == len(b) == 1 and a[0] == b[0], 'Incorrect gene identity.')
            lookup[a[0]] = j
        barcodes = file['obs/barcode'][:].astype(str).tolist()
        r, c, tissue = [file['obs/'+v][:] for v in ('array_row', 'array_col', 'in_tissue')]
        require(len(set(barcodes)) == len(barcodes) == len(r) == len(c) == len(tissue) == n and
                np.all(tissue == 1) and len(set(zip(r, c))) == n and np.all((r+c)%2 == 0) and
                r.min() >= 0 and r.max() < 78 and c.min() >= 0 and c.max() < 128, 'Invalid lattice.')
        ptr, ix, values = [x[v][:] for v in ('indptr','indices','data')]
    require(all(v.dtype.kind in 'iu' for v in (ptr, ix, values)) and len(ptr) == n+1 and
            ptr[0] == 0 and ptr[-1] == len(ix) == len(values) and np.all(ptr[1:] >= ptr[:-1]) and
            ix.min() >= 0 and ix.max() < features and values.min() > 0, 'Invalid counts.')
    active = ptr[1:] > ptr[:-1]
    starts = ptr[:-1][active]
    ordered = ix[1:] > ix[:-1]
    ordered[starts[1:]-1] = True
    require(ordered.all(), 'Duplicate or unordered features.')
    totals = np.zeros(n, dtype=np.int64)
    totals[active] = np.add.reduceat(values, starts, dtype=np.int64)
    labels = lookup[ix]
    hits = np.flatnonzero(labels >= 0)
    selected = np.zeros((n, len(GENES)), dtype=np.int64)
    selected[np.searchsorted(ptr[1:], hits, side='right'), labels[hits]] = values[hits]
    require(np.all(selected.sum(axis=1) <= totals), 'Panel counts exceed library sizes.')
    for k in sorted(np.flatnonzero(active), key=barcodes.__getitem__):
        yield (row['gsm_id'], row['group'], barcodes[k], r[k], c[k], totals[k], *selected[k].tolist())


def extract(args):
    target = args.output.absolute()
    require(not target.resolve().is_relative_to(Path(__file__).resolve().parent),
            'Choose a new private output file outside the software directory.')
    require(not target.exists() and not target.is_symlink() and target.parent.is_dir(),
            'Choose a new output path with an existing parent.')
    require(shutil.which('zstd'), 'zstd must be available on PATH.')
    entries = catalogue(args.catalog, args.samples)
    # Buffer until successful verification. Never overwrite an existing file.
    out = io.StringIO(newline='')
    writer = csv.writer(out, delimiter='\t', lineterminator='\n')
    writer.writerow(['section','donor','barcode','row','col','total',*GENES])
    retained = 0
    for i, row in enumerate(entries, 1):
        for record in counts(row, read_archive(args.archives, row)):
            writer.writerow(record)
            retained += 1
        if i == 1 or i % 20 == 0 or i == len(entries):
            print(f'Checked {i}/{len(entries)} sections', file=sys.stderr, flush=True)
    data = out.getvalue().encode('utf-8')
    require(retained == 1034847 and digest(data) == PANEL_SHA, 'Panel verification failed.')
    with open(target, 'xb', opener=lambda name, flags: os.open(name, flags, 0o600)) as f:
        f.write(data)
    print(json.dumps(dict(sections=len(entries), donor_keys=45, rows=retained, sha256=PANEL_SHA)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('samples', 'catalog', 'archives', 'output'):
        parser.add_argument('--'+key, type=Path, required=True)
    try:
        extract(parser.parse_args())
    except (ValueError, OSError, subprocess.SubprocessError, tarfile.TarError) as error:
        parser.error(str(error))
