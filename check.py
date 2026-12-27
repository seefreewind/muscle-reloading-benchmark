"""Validate the release from its root without scientific Python dependencies."""
import csv
import hashlib
import math
import sys
from pathlib import Path

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def table(i):
    path, = Path('results').glob(f'S{i}_*.tsv')
    with path.open(encoding='utf-8') as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    if not rows or any(None in r or None in r.values() for r in rows):
        raise ValueError(path)
    return rows

for line in Path('SHA256SUMS').read_text().splitlines():
    expected, filename = line.split('  ', 1)
    if digest(Path(filename)) != expected:
        raise ValueError(filename)
tables = {i: table(i) for i in range(1, 19)}
for cohort in ('long', 'early'):
    rows = [r for r in tables[2] if r['cohort'] == cohort]
    rho = {float(r['weight']): float(r['rho']) for r in rows}
    print(cohort, rows[0]['N'], 'delta', round(rho[1] - rho[0], 6))
for r in tables[6]:
    if int(r['n']) != len(tables[7]) or not math.isclose(
        float(r['M2']) - float(r['M1']), float(r['delta']), abs_tol=1e-12
    ):
        raise ValueError(r)
print('Checksums and 18 tables OK')
if '--prepare' in sys.argv:
    with open('inputs.tsv') as f:
        for entry in csv.DictReader(f, delimiter='\t'):
            dst = Path(entry['path'])
            src = Path('results') / dst.name
            if not src.exists():
                continue
            if digest(src) != entry['sha256'] or (dst.exists() and digest(dst) != entry['sha256']):
                raise ValueError(dst)
            dst.parent.mkdir(exist_ok=True)
            if not dst.exists():
                dst.write_bytes(src.read_bytes())
            print(dst)
