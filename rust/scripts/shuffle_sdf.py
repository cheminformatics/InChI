#!/usr/bin/env python3
"""Write an SDF with the same structures drawn in a random atom and bond order (V2000 only).
Wedge bonds keep their direction (first atom = stereocentre). Records with V3000, aliases, Sgroups or other
atom-indexed lines beyond M CHG/RAD/ISO are left out. usage: shuffle_sdf.py in.sdf out.sdf [seed]"""
import sys, random, re
src, dst = sys.argv[1:3]
random.seed(int(sys.argv[3]) if len(sys.argv) > 3 else 1)

def shuffle(rec):
    L = rec.split('\n')
    L = [l.rstrip('\r') for l in L]
    if len(L) < 5 or 'V2000' not in L[3] and 'V3000' in L[3]:
        return None
    try:
        na, nb = int(L[3][0:3]), int(L[3][3:6])
        atoms, bonds, rest = L[4:4+na], L[4+na:4+na+nb], L[4+na+nb:]
        end = next(i for i, l in enumerate(rest) if l.startswith('M  END'))
        order = list(range(na)); random.shuffle(order)          # new position -> old index
        new = {old + 1: i + 1 for i, old in enumerate(order)}
        out_bonds = [f'{new[int(b[0:3])]:3d}{new[int(b[3:6])]:3d}{b[6:]}' for b in bonds]
        random.shuffle(out_bonds)
        props = []
        for l in rest[:end]:
            if not re.match(r'M  (CHG|RAD|ISO)', l):
                return None
            f = l[9:].split()
            props.append(l[:9] + ''.join(f' {new[int(a)]:3d} {int(v):3d}' for a, v in zip(f[::2], f[1::2])))
    except (ValueError, KeyError, StopIteration):
        return None
    return '\n'.join(L[:4] + [atoms[i] for i in order] + out_bonds + props + rest[end:])

recs = re.split(r'(?m)^\$\$\$\$\r?\n', open(src, 'rb').read().decode('latin1'))
done = [s for s in (shuffle(r) for r in recs if r.strip()) if s is not None]
open(dst, 'wb').write(''.join((s if s.endswith('\n') else s + '\n') + '$$$$\n' for s in done).encode('latin1'))
print(f'{len(done)} of {sum(1 for r in recs if r.strip())} records shuffled', file=sys.stderr)
