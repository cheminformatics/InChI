#!/usr/bin/env python3
"""Compare Rust inchi-simple with the C inchi-1 on the records of an SDF.
usage: diff_inchi.py <c inchi-1> <rust inchi-simple> file.sdf [max_records] [offset]
Only the first line of each C result (InChI=...) is compared. MAIN_ONLY=1 drops C's stereo layers first. FIXEDH=1 runs
both with -FixedH / --fixed-h (every difference is then a MISMATCH, whatever layers C writes). Categories:
  match / mismatch (both produced a string) / unsupported (Rust declined) / error."""
import sys, os, subprocess, tempfile, collections
from concurrent.futures import ThreadPoolExecutor

c_exe, r_exe, path = sys.argv[1:4]
maxn = int(sys.argv[4]) if len(sys.argv) > 4 else 10**9
off = int(sys.argv[5]) if len(sys.argv) > 5 else 0
data = open(path, 'rb').read()
recs, cur = [], []
for line in data.splitlines(keepends=True):
    cur.append(line)
    if line.startswith(b'$$$$'):
        recs.append(b''.join(cur)); cur = []
recs = recs[off:off + maxn]
import atexit, shutil
tmp = tempfile.mkdtemp()
atexit.register(shutil.rmtree, tmp, ignore_errors=True)
sub = os.path.join(tmp, 'sub.sdf'); open(sub, 'wb').write(b''.join(recs))
fixedh = bool(os.environ.get('FIXEDH'))
rust = subprocess.run([r_exe, sub] + (['--fixed-h'] if fixedh else []), capture_output=True, text=True, errors='replace').stdout.splitlines()
rust = rust[:len(recs)]

def run_c(i):
    f = os.path.join(tmp, f'r{i}.sdf'); o = os.path.join(tmp, f'r{i}.out')
    open(f, 'wb').write(recs[i])
    subprocess.run([c_exe, f, o, '-AuxNone', '-NoLabels', '-Key'][:5] + (['-FixedH'] if fixedh else []), capture_output=True)
    try:
        for l in open(o, errors='replace'):
            if l.startswith('InChI='):
                return l.strip()
    except FileNotFoundError:
        pass
    return None

with ThreadPoolExecutor(8) as ex:
    cres = list(ex.map(run_c, range(len(recs))))
cat = collections.Counter(); bad = []
unsup = collections.Counter()
for i, (c, r) in enumerate(zip(cres, rust)):
    if c and os.environ.get('MAIN_ONLY'):
        c = '/'.join(l for l in c.split('/') if l[:1] not in ('b', 't', 'm', 's') or l.startswith('InChI'))
    if r.startswith('UNSUPPORTED'):
        cat['unsupported'] += 1; unsup[r.split()[1]] += 1
    elif r.startswith('ERROR') or c is None:
        cat['error' if c is None and r.startswith('ERROR') else 'err-mismatch'] += 1
    elif c == r:
        cat['match'] += 1
    else:
        import re
        layers = c.split('/')[2:]
        extra = set() if fixedh else {l[0] for l in layers if l[0] not in 'chqpbtmsi'}
        if extra:
            cat['mismatch-out-of-scope'] += 1
            for e in extra: unsup['C has /' + e if e != 'taut' else 'C has mobile H'] += 1
        else:
            cat['MISMATCH'] += 1; bad.append((off + i, c, r))
print(dict(cat), 'of', len(recs))
print('unsupported reasons:', dict(unsup))
for i, c, r in bad[:12]:
    print(f'#{i}\n  C   {c}\n  Rust{r}')
