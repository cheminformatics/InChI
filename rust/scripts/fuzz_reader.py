#!/usr/bin/env python3
"""Reader equivalence test: corrupted SDF files (deleted and inserted bytes, CR, NUL, very long lines, truncations) must give
the same output with two builds of inchi-simple (stdout and exit status).
usage: fuzz_reader.py <reference inchi-simple> <new inchi-simple> <source.sdf> [files=400] [seed=1]"""
import sys, random, subprocess, tempfile, os
ref, new, src = sys.argv[1:4]
nfiles = int(sys.argv[4]) if len(sys.argv) > 4 else 400
rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
recs = open(src, 'rb').read().split(b'$$$$\n')
recs = [r + b'$$$$\n' for r in recs if r.strip()]
INS = [b'\r', b'\0', b'\n', b'\r\r\n', b'\r\n', b' ', b'A' * 300, b'\n' * 5, b'M  END\n', b'$$$$\n', b'> <X>\n', b'\x1a']
bad = 0
with tempfile.TemporaryDirectory() as t:
    for k in range(nfiles):
        data = bytearray(b''.join(rng.sample(recs, min(len(recs), rng.randint(1, 60)))))
        for _ in range(rng.randint(0, 25)):
            if not data: break
            p = rng.randrange(len(data)); op = rng.random()
            if op < 0.35: del data[p:p + rng.randint(1, 8)]
            elif op < 0.85: data[p:p] = rng.choice(INS)
            elif op < 0.95: data[p] = rng.randrange(256)
            else: del data[p:]
        f = os.path.join(t, 'f.sdf'); open(f, 'wb').write(data)
        out = []
        for exe in (ref, new):
            r = subprocess.run([exe, f], capture_output=True)
            out.append((r.returncode, r.stdout))
        # the same through a pipe (stream with short reads)
        for exe in (ref, new):
            r = subprocess.run([exe, '-'], input=bytes(data), capture_output=True)
            out.append((r.returncode, r.stdout))
        if not (out[0] == out[1] and out[2] == out[3] and out[0] == out[2]):
            bad += 1; print('DIFFERENT', k, [o[0] for o in out]); open(f'/tmp/fuzz_reader_{k}.sdf', 'wb').write(data)
print('files', nfiles, 'different', bad)
