#!/usr/bin/env python3
"""Compare inchi-simple with the C inchi-1 on a whole (gzipped) SDF, record by record, streaming it in chunks.
usage: diff_big.py <c inchi-1> <rust inchi-simple> file.sdf[.gz] [--shuffle SEED] [--chunk N] [--jobs N] [--bad out.txt]
Categories: match / mismatch (both gave a string, different) / refused (Rust UNSUPPORTED) / both-reject (C no InChI, Rust
ERROR) / err-mismatch (one gives a string, the other an error). The last line is a JSON summary; mismatches go to --bad.
C's output is aligned by its `Structure: N` labels. The default mode of the Rust binary is tested (no --check-order)."""
import sys, os, gzip, json, random, subprocess, tempfile, shutil, argparse, collections
from concurrent.futures import ThreadPoolExecutor

ap = argparse.ArgumentParser()
ap.add_argument('c_exe'); ap.add_argument('r_exe'); ap.add_argument('path')
ap.add_argument('--shuffle', type=int, default=0)
ap.add_argument('--chunk', type=int, default=4000)
ap.add_argument('--jobs', type=int, default=16)
ap.add_argument('--bad', default='')
ap.add_argument('--fixed-h', action='store_true', help='C with -FixedH, the port with --fixed-h')
a = ap.parse_args()
tmp = tempfile.mkdtemp()


def records(path):
    op = gzip.open if path.endswith('.gz') else open
    cur = []
    with op(path, 'rb') as f:
        for line in f:
            cur.append(line)
            if line.startswith(b'$$$$'):
                yield b''.join(cur); cur = []


def shuffled(rec):
    """The atom and bond shuffle of shuffle_sdf.py (same rule, same records left out); None if the record cannot be shuffled."""
    import re
    L = [l.rstrip('\r') for l in rec.decode('latin1').split('\n')]
    if len(L) < 5 or 'V2000' not in L[3] and 'V3000' in L[3]:
        return None
    try:
        na, nb = int(L[3][0:3]), int(L[3][3:6])
        atoms, bonds, rest = L[4:4+na], L[4+na:4+na+nb], L[4+na+nb:]
        end = next(i for i, l in enumerate(rest) if l.startswith('M  END'))
        order = list(range(na)); random.shuffle(order)
        new = {old + 1: i + 1 for i, old in enumerate(order)}
        out_bonds = [f'{new[int(b[0:3])]:3d}{new[int(b[3:6])]:3d}{b[6:]}' for b in bonds]
        random.shuffle(out_bonds)
        props = []
        for l in rest[:end]:
            if not re.match(r'M  (CHG|RAD|ISO)', l):
                return None
            f = l[9:].split()
            props.append(l[:9] + ''.join(f' {new[int(x)]:3d} {int(v):3d}' for x, v in zip(f[::2], f[1::2])))
    except (ValueError, KeyError, StopIteration):
        return None
    s = '\n'.join(L[:4] + [atoms[i] for i in order] + out_bonds + props + rest[end:])
    return (s if s.endswith('\n') else s + '\n').encode('latin1')


def chunks():
    random.seed(a.shuffle)
    buf = []
    for r in records(a.path):
        if a.shuffle:
            r = shuffled(r.rsplit(b'$$$$', 1)[0])
            if r is None:
                continue
            r += b'$$$$\n'
        buf.append(r)
        if len(buf) == a.chunk:
            yield buf; buf = []
    if buf:
        yield buf


def run_chunk(t):
    k, recs = t
    f = os.path.join(tmp, f'c{k}.sdf'); open(f, 'wb').write(b''.join(recs))
    o = f + '.out'
    subprocess.run([a.c_exe, f, o, f + '.log', '-AuxNone'] + (['-FixedH'] if a.fixed_h else []), capture_output=True)
    c = {}
    try:
        n = None
        for l in open(o, errors='replace'):
            if l.startswith('Structure:'):
                n = int(l.split()[1])
            elif l.startswith('InChI=') and n is not None:
                c[n] = l.strip(); n = None
    except FileNotFoundError:
        pass
    r = subprocess.run([a.r_exe, f] + (['--fixed-h'] if a.fixed_h else []), capture_output=True, text=True, errors='replace').stdout.splitlines()
    cat = collections.Counter(); bad = []
    for i in range(len(recs)):
        cs = c.get(i + 1); rs = r[i] if i < len(r) else ''
        if rs.startswith('InChI='):
            if cs == rs: cat['match'] += 1
            elif cs is None: cat['err-mismatch'] += 1; bad.append((k * a.chunk + i, cs, rs))
            else: cat['mismatch'] += 1; bad.append((k * a.chunk + i, cs, rs))
        elif rs.startswith('UNSUPPORTED'):
            cat['refused'] += 1; cat['refused ' + rs.split()[-1]] += 1
        else:
            if cs is None: cat['both-reject'] += 1
            else: cat['err-mismatch'] += 1; bad.append((k * a.chunk + i, cs, rs))
    os.remove(f); os.path.exists(o) and os.remove(o); os.path.exists(f + '.log') and os.remove(f + '.log')
    return len(recs), cat, bad


total = collections.Counter(); n = 0; nbad = 0
out = open(a.bad, 'w') if a.bad else None
with ThreadPoolExecutor(a.jobs) as ex:
    pending = []
    def drain(limit):
        global n, nbad
        while len(pending) > limit:
            m, cat, bad = pending.pop(0).result()
            n += m; total.update(cat); nbad += len(bad)
            for b in bad:
                print('BAD', b[0], file=sys.stderr, flush=True)
                if out: out.write(f'{b[0]}\n C   {b[1]}\n Rust {b[2]}\n'); out.flush()
    for k, recs in enumerate(chunks()):
        pending.append(ex.submit(run_chunk, (k, recs)))
        drain(a.jobs * 2)
    drain(0)
shutil.rmtree(tmp, ignore_errors=True)
print(json.dumps({'file': os.path.basename(a.path), 'shuffle': a.shuffle, 'records': n, **dict(total)}))
