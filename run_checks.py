"""Offline verification entry point. Run with assertions enabled."""
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile
import sys

root = Path(__file__).resolve().parent
if not __debug__ or sys.argv[1:]:
    raise SystemExit('Use python -I -S -B run_checks.py')
def unique(parts):
    d = dict(parts)
    if len(d) != len(parts):
        raise ValueError('Duplicate entry in checksum file')
    return d

hashes = json.loads((root/'checksums.json').read_bytes(), object_pairs_hook=unique)
required = {'review/check_counts.py', 'review/nab_domains.py', 'review/smd_weights.py',
            'runs/D05/raw.jsonl', 'runs/H01/ranks.json', 'proof.json', 'reversal-catalog.csv'}
if not required.issubset(hashes):
    raise ValueError('Incomplete checksum list')
for entry, digest in hashes.items():
    p = (root/entry).resolve()
    if not p.is_relative_to(root) or hashlib.sha256(p.read_bytes()).hexdigest() != digest:
        raise ValueError('Changed file: ' + entry)
for item in json.loads((root/'protocol/index.json').read_bytes()):
    assert hashlib.sha256((root/item['file']).read_bytes()).hexdigest() == item['sha256']
scripts = ['review/check_proof.py','review/proof_tests.py','review/macro_check.py',
           'review/check_spacings.py','review/nab_table_replay.py','review/explain_failure.py','review/check_counts.py',
           'tests/theorem1.py','tests/theorem2.py','tests/constant_files.py','review/game_toy.py']
for script in scripts:
    print('Checking', script, flush=True)
    proc = subprocess.run([sys.executable, '-I', '-S', '-B',script],cwd=root,stdout=subprocess.PIPE,check=True)
    if script not in ('review/game_toy.py','review/macro_check.py'):
        print(proc.stdout.decode('utf-8').strip()[-500:])
with tempfile.TemporaryDirectory(prefix='nab_') as tmp:
    print('Checking review/nab_domains.py', flush=True)
    subprocess.run([sys.executable, '-I', '-S', '-B', 'review/nab_domains.py', str(Path(tmp)/'tables')],
                   cwd=root, check=True, stdout=subprocess.PIPE)
print('All',len(scripts)+1,'offline checks passed.')
