#!/usr/bin/env python3
"""Dump C's normalisation state for every record of an SDF and check that the instrumented binary writes the same
InChI as the clean reference. usage: norm_dump.py <inchi-1> <inchi-1-dump> file.sdf out.txt [max_records]
out.txt: per record a line 'R <index>' followed by the IN/OUT/A/T/CANON lines (format in build_norm_dump.sh)."""
import sys, os, re, subprocess, tempfile, shutil, collections
from concurrent.futures import ThreadPoolExecutor
ref, dump, path, out = sys.argv[1:5]
maxn = int(sys.argv[5]) if len(sys.argv) > 5 else 10**9
recs = [r for r in re.split(r'(?m)^\$\$\$\$\r?\n', open(path, 'rb').read().decode('latin1')) if r.strip()][:maxn]
tmp = tempfile.mkdtemp()

def run(i):
    f = os.path.join(tmp, f'r{i}.sdf')
    open(f, 'wb').write((recs[i] + '$$$$\n').encode('latin1'))
    res = []
    for exe, tag in ((ref, 'c'), (dump, 'd')):
        p = subprocess.run([exe, f, f + tag, '-AuxNone', '-NoLabels'], capture_output=True, env=dict(os.environ, NORM_DUMP='1'))
        try:
            inchi = [l for l in open(f + tag, errors='replace') if l.startswith('InChI=')]
        except FileNotFoundError:
            inchi = []
        res.append((p.returncode, inchi, p.stderr.decode('latin1')))
    lines = [l for l in res[1][2].splitlines() if re.match(r'(IN|OUT|A|T|CHANGED|CANON|ORD|SYM|CT|TCT|GEOM|X|Y|RH|STEREO|SC|SCI|SB|ISTEREO|ISC|ISCI|ISB) \d|RMV (centre|bond) \d|CALC centre \d|TRY (centre|bond) \d|TIE centre|CTC|CTD|CRANK \d|CPAR|CBPAR|CNL|PAR (before|set|marked)|BPAR (before|set|marked)|RANKS \d', l)]
    status = 'same' if res[0][:2] == res[1][:2] else 'DIFFERENT'
    return status, lines

count = collections.Counter()
with ThreadPoolExecutor(8) as ex, open(out, 'w') as o:
    for i, (status, lines) in enumerate(ex.map(run, range(len(recs)))):
        count[status] += 1
        count['components'] += sum(l.startswith('OUT ') for l in lines)
        if status != 'same' and count[status] <= 5:
            print('differs: record', i, file=sys.stderr)
        o.write(f'R {i}\n' + ''.join(l + '\n' for l in lines))
shutil.rmtree(tmp, ignore_errors=True)
print(dict(count), 'of', len(recs))
