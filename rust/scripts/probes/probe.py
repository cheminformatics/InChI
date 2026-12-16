#!/usr/bin/env python3
"""Differential probes: build molfiles from simple SMILES and compare C inchi-1 with inchi-simple.

usage: probe.py [--mode flat|wedge|3d|jitter|linear] [--iso heavy|dt] [--seeds N] [--show-ref] smiles.txt...
  flat   2D layout without wedges
  wedge  2D layout with seeded random wedges/hashes
  3d     seeded 3D embedding (real z coordinates, planar double bonds)
  jitter wedge mode with every atom displaced at random (non-ideal angles and lengths)
  linear flat mode with one (non-ring) substituent of each double-bond end drawn at 168-180 degrees to the double bond
--iso heavy puts 1-5 random isotope labels (M  ISO) on the atoms; --iso dt adds 1-3 explicit D/T atoms on
carbons (sometimes with one heavy label). The seed drives both the labels and the layout.
SMILES subset: organic atoms, [X+]/[X-], - = #, branches, ring digits. Lowercase c n o s p write aromatic
(type 4) bonds; [nH] and [NH^] add an explicit H atom."""
import argparse, math, os, random, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..'))
C_EXE = os.path.join(ROOT, 'build-std', 'bin', 'inchi-1')  # released Standard InChI (scripts/build_std_oracle.sh)
R_EXE = os.environ.get('RUST_INCHI', os.path.join(ROOT, 'rust', 'target', 'release', 'inchi-simple'))


def parse(smi):
    atoms, bonds, stack, rings, prev, order, i = [], [], [], {}, None, 1, 0
    arom, single, pyrrole = [], False, []
    while i < len(smi):
        c = smi[i]
        if c == '(': stack.append(prev); i += 1; continue
        if c == ')': prev = stack.pop(); i += 1; continue
        if c in '=#-': order = {'=': 2, '#': 3, '-': 1}[c]; single = c == '-'; i += 1; continue
        if c == '.': prev = None; i += 1; continue
        if c in '/\\': i += 1; continue
        if c.isdigit():
            if c in rings:
                j, o = rings.pop(c); o = max(o, order)
                bonds.append((j, prev, 4 if o == 1 and not single and arom[j] and arom[prev] else o))
            else:
                rings[c] = (prev, order)
            order, single = 1, False; i += 1; continue
        if c == '[':
            j = smi.index(']', i)
            m = re.match(r'([A-Z][a-z]?|[cnosp])(H\d*)?([+-]\d*)?', smi[i + 1:j])
            el, hs, g = m.group(1), m.group(2), m.group(3)
            low = el.islower(); el = el.capitalize()
            if (low and hs) or '^' in smi[i + 1:j]: pyrrole.append(len(atoms))
            ch = 0 if not g else (1 if g[0] == '+' else -1) * int(g[1:] or 1)
            i = j + 1
        else:
            el = re.match(r'Cl|Br|[BCNOSPFIcnosp]', smi[i:]).group(0); i += len(el); ch = 0
            low = el.islower(); el = el.capitalize()
        atoms.append((el, ch)); arom.append(low)
        if prev is not None:
            bonds.append((prev, len(atoms) - 1, 4 if order == 1 and not single and low and arom[prev] else order))
        prev, order, single = len(atoms) - 1, 1, False
    for a in pyrrole:
        atoms.append(('H', 0)); bonds.append((a, len(atoms) - 1, 1))
    return atoms, bonds


def adjacency(n, bonds):
    adj = [[] for _ in range(n)]
    for a, b, t in bonds:
        adj[a].append((b, t)); adj[b].append((a, t))
    return adj


def layout2d(atoms, bonds):
    adj = adjacency(len(atoms), bonds)
    pos, comp = {}, 0
    for s in range(len(atoms)):
        if s in pos: continue
        st = [(s, 0.0, 0.0, 0.0)]
        while st:
            u, x, y, ang = st.pop()
            if u in pos: continue
            pos[u] = (x + comp * 40, y, 0.0)
            for t, (w, _) in enumerate(adj[u]):
                if w in pos: continue
                a = ang + (t - (len(adj[u]) - 1) / 2) * 1.0 + 0.3
                st.append((w, x + 1.5 * math.cos(a), y + 1.5 * math.sin(a), a))
        comp += 1
    return [pos[i] for i in range(len(atoms))]


def embed3d(atoms, bonds, rnd, iters=1500):
    """Distance-constraint relaxation: 1-2, 1-3, planar 1-4 around double bonds, weak repulsion."""
    n = len(atoms)
    adj = adjacency(n, bonds)
    L = 1.5
    want = {}
    sp2 = [any(t == 2 for _, t in adj[i]) for i in range(n)]
    for a, b, _ in bonds:
        want[frozenset((a, b))] = (L, 1.0)
    for i in range(n):
        ang = math.radians(120 if sp2[i] else 109.47)
        for x, (u, _) in enumerate(adj[i]):
            for w, _ in adj[i][x + 1:]:
                want.setdefault(frozenset((u, w)), (2 * L * math.sin(ang / 2), 0.5))
    cis, trans = L * 2.0, L * math.sqrt(7.0)
    for a, b, t in bonds:
        if t != 2: continue
        sa = [u for u, _ in adj[a] if u != b]
        sb = [u for u, _ in adj[b] if u != a]
        flip = rnd.random() < 0.5
        for x, u in enumerate(sa):
            for y, w in enumerate(sb):
                if u != w:
                    want.setdefault(frozenset((u, w)), (cis if (x + y + flip) % 2 == 0 else trans, 0.4))
    p = [[rnd.uniform(-3, 3) for _ in range(3)] for _ in range(n)]
    for it in range(iters):
        f = [[0.0] * 3 for _ in range(n)]
        for i in range(n):
            for j in range(i + 1, n):
                d = [p[j][k] - p[i][k] for k in range(3)]
                r = math.sqrt(sum(v * v for v in d)) or 1e-3
                c = want.get(frozenset((i, j)))
                if c: g = c[1] * (r - c[0])
                elif r < 3.0: g = 0.05 * (r - 3.0)
                else: continue
                for k in range(3):
                    f[i][k] += g * d[k] / r; f[j][k] -= g * d[k] / r
        step = 0.25 if it < iters / 2 else 0.1
        for i in range(n):
            for k in range(3):
                p[i][k] += step * f[i][k]
    return [tuple(v) for v in p]


MASSES = {'C': (11, 12, 13, 14), 'N': (14, 15), 'O': (16, 17, 18), 'S': (32, 33, 34, 36), 'Cl': (35, 37), 'Br': (79, 81)}


def labels(atoms, bonds, kind, rnd):
    """Return (atoms, bonds, {1-based atom: mass}) with random isotope labels / explicit D and T."""
    cand = [i for i, (e, _) in enumerate(atoms) if e in MASSES]
    iso = {}
    if kind == 'heavy' and cand:
        for i in rnd.sample(cand, rnd.randint(1, min(5, len(cand)))):
            iso[i + 1] = rnd.choice(MASSES[atoms[i][0]])
    elif kind == 'dt':
        carbons = [i for i, (e, _) in enumerate(atoms) if e == 'C']
        atoms, bonds = list(atoms), list(bonds)
        for _ in range(rnd.randint(1, 3) if carbons else 0):
            atoms.append((rnd.choice('DDT'), 0))
            bonds.append((rnd.choice(carbons), len(atoms) - 1, 1))
        if cand and rnd.random() < 0.4:
            i = rnd.choice(cand)
            iso[i + 1] = rnd.choice(MASSES[atoms[i][0]])
    return atoms, bonds, iso


def molfile(smi, mode='flat', seed=0, kind=None):
    atoms, bonds = parse(smi)
    rnd = random.Random(seed * 7919 + 13)
    iso = {}
    if kind:
        atoms, bonds, iso = labels(atoms, bonds, kind, random.Random(f'{smi} {seed}'))
    stereo = [0] * len(bonds)
    if mode == '3d':
        pos = embed3d(atoms, bonds, rnd)
    else:
        pos = layout2d(atoms, bonds)
    if mode == 'linear':
        adj = adjacency(len(atoms), bonds)
        pos = list(pos)
        for a, b, t in bonds:
            if t != 2: continue
            end, other = (a, b) if rnd.random() < 0.5 else (b, a)
            subs = [u for u, _ in adj[end] if u != other]
            if not subs: continue
            s = rnd.choice(subs)
            base = math.atan2(pos[other][1] - pos[end][1], pos[other][0] - pos[end][0])
            ang = base + rnd.choice((-1, 1)) * math.radians(rnd.choice((168, 172, 174, 176, 177, 178, 178.5, 179, 180)))
            # rotate the whole branch behind s about the end atom; ring substituents are left alone
            branch, todo = {s}, [s]
            while todo:
                for w, _ in adj[todo.pop()]:
                    if w != end and w not in branch:
                        branch.add(w); todo.append(w)
            if any(w in branch for w, _ in adj[end] if w != s): continue
            turn = ang - math.atan2(pos[s][1] - pos[end][1], pos[s][0] - pos[end][0])
            cx, cy = pos[end][0], pos[end][1]
            for w in branch:
                x, y = pos[w][0] - cx, pos[w][1] - cy
                pos[w] = (cx + x * math.cos(turn) - y * math.sin(turn), cy + x * math.sin(turn) + y * math.cos(turn), 0.0)
    if mode == 'jitter':
        pos = [(x + rnd.uniform(-0.6, 0.6), y + rnd.uniform(-0.6, 0.6), z) for x, y, z in pos]
    if mode in ('wedge', 'jitter'):
        adj = adjacency(len(atoms), bonds)
        bonds = list(bonds)
        used = set()
        for k, (a, b, t) in enumerate(bonds):
            if t != 1 or rnd.random() > 0.45: continue
            if rnd.random() < 0.5: a, b = b, a
            if len(adj[a]) < 3 or a in used: a, b = b, a
            if len(adj[a]) < 3: continue
            used.add(a); bonds[k] = (a, b, t); stereo[k] = rnd.choice((1, 6))
    out = ['', '  probe', '', f'{len(atoms):3d}{len(bonds):3d}  0  0  0  0  0  0  0  0999 V2000']
    for (e, c), (x, y, z) in zip(atoms, pos):
        code = {0: 0, 1: 3, 2: 2, 3: 1, -1: 5, -2: 6}[c]
        out.append(f'{x:10.4f}{y:10.4f}{z:10.4f} {e:<3} 0{code:3d}  0  0  0  0')
    for (a, b, t), s in zip(bonds, stereo):
        out.append(f'{a + 1:3d}{b + 1:3d}{t:3d}{s:3d}')
    items = sorted(iso.items())
    for i in range(0, len(items), 8):
        chunk = items[i:i + 8]
        out.append(f'M  ISO{len(chunk):3d}' + ''.join(f'{a:4d}{m:4d}' for a, m in chunk))
    out += ['M  END', '']
    return '\n'.join(out)


def run_one(job):
    smi, mode, seed, tmp, k, *kind = job
    f, o = os.path.join(tmp, f'{k}.mol'), os.path.join(tmp, f'{k}.out')
    open(f, 'w').write(molfile(smi, mode, seed, *kind))
    subprocess.run([C_EXE, f, o, '-AuxNone'], capture_output=True)
    c = next((l.strip() for l in open(o) if l.startswith('InChI=')), None) if os.path.exists(o) else None
    r = subprocess.run([R_EXE, f], capture_output=True, text=True).stdout.split('\n')[0].strip()
    if not r or r.startswith(('UNSUPPORTED', 'ERROR')): st = 'REF'
    else: st = 'OK' if c == r else 'BAD'
    return st, smi, seed, c, r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--mode', choices=('flat', 'wedge', '3d', 'jitter', 'linear'), default='flat')
    ap.add_argument('--iso', choices=('heavy', 'dt'))
    ap.add_argument('--seeds', type=int, default=1)
    ap.add_argument('--show-ref', action='store_true')
    ap.add_argument('--max-show', type=int, default=15)
    ap.add_argument('files', nargs='+')
    a = ap.parse_args()
    smis = [s for f in a.files for s in open(f).read().split()]
    with tempfile.TemporaryDirectory() as tmp, ThreadPoolExecutor(8) as ex:
        jobs = [(s, a.mode, d, tmp, f'{i}_{d}', a.iso) for i, s in enumerate(smis) for d in range(a.seeds)]
        res = list(ex.map(run_one, jobs))
    count = {k: sum(r[0] == k for r in res) for k in ('OK', 'BAD', 'REF')}
    shown = 0
    for st, smi, seed, c, r in res:
        if (st == 'BAD' or (a.show_ref and st == 'REF')) and shown < a.max_show:
            print(st, smi, 'seed', seed, *(['iso', a.iso] if a.iso else []), '\n  C   ', c, '\n  Rust', r); shown += 1
    print(a.mode, *([a.iso] if a.iso else []), count)


if __name__ == '__main__':
    main()
