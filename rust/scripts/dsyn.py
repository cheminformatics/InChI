#!/usr/bin/env python3
"""Synthetic isotope test: add a D or T on a random N/O/S of SDF records and compare
the Rust inchi-simple with the C inchi-1.
usage: dsyn.py <c inchi-1> <rust inchi-simple> file.sdf max_records [seed]"""
import sys,subprocess,random,os,tempfile,atexit,shutil
from concurrent.futures import ThreadPoolExecutor
C,R,path=sys.argv[1:4]
N=int(sys.argv[4]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 1
S=tempfile.mkdtemp()
atexit.register(shutil.rmtree,S,ignore_errors=True)
random.seed(seed)
recs=[];cur=[]
for line in open(path,'rb').read().splitlines(keepends=True):
    cur.append(line)
    if line.startswith(b'$$$$'): recs.append(b''.join(cur)); cur=[]
def mod(rec):
    L=rec.decode('latin1').split('\n')
    if len(L)<5 or 'V2000' not in L[3]: return None
    na=int(L[3][0:3]); nb=int(L[3][3:6])
    atoms=L[4:4+na]; bonds=L[4+na:4+na+nb]
    rest=L[4+na+nb:]
    if any(l.startswith('M  ISO') or l.startswith('M  CHG') for l in rest): return None
    el=[a[31:34].strip() for a in atoms]
    cand=[]
    for b in bonds:
        x=int(b[0:3])-1; y=int(b[3:6])-1
        if el[x]=='H' and el[y] in ('N','O','S'): cand.append(x)
        if el[y]=='H' and el[x] in ('N','O','S'): cand.append(y)
    if not cand:
        bs=[0]*na
        for b in bonds:
            o=int(b[6:9]); o=1.5 if o==4 else o
            bs[int(b[0:3])-1]+=o; bs[int(b[3:6])-1]+=o
        c2=[i for i in range(na) if (el[i]=='O' and bs[i]==1) or (el[i]=='S' and bs[i]==1) or (el[i]=='N' and bs[i] in (1,2))]
        if not c2: return None
        i=random.choice(c2); iso=random.choice([2,2,3])
        hl=atoms[i][:31]+'H   0  0  0  0  0  0  0  0  0  0  0  0'
        k=next(j for j,l in enumerate(rest) if l.startswith('M  END'))
        L2=L[:3]+[f'{na+1:3d}{nb+1:3d}'+L[3][6:]]+atoms+[hl]+bonds+[f'{i+1:3d}{na+1:3d}  1  0']+rest[:k]+[f'M  ISO  1 {na+1:3d} {iso:3d}']+rest[k:]
        return '\n'.join(L2)
    i=random.choice(cand); iso=random.choice([2,2,3])
    k=next(j for j,l in enumerate(rest) if l.startswith('M  END'))
    L2=L[:4+na+nb]+rest[:k]+[f'M  ISO  1 {i+1:3d} {iso:3d}']+rest[k:]
    return '\n'.join(L2)
out=[]
idx=list(range(len(recs))); random.shuffle(idx)
for i in idx:
    m=mod(recs[i])
    if m: out.append((i,m))
    if len(out)>=N: break
def one(t):
    k,(i,m)=t
    f=f'{S}/{k}.mol'; open(f,'w').write(m)
    subprocess.run([C,f,f+'.o','-AuxNone','-NoLabels']+(['-FixedH'] if os.environ.get('FIXEDH') else []),capture_output=True)
    c=next((l.strip() for l in open(f+'.o',errors='replace') if l.startswith('InChI=')),None) if os.path.exists(f+'.o') else None
    r=subprocess.run([R]+(['--fixed-h'] if os.environ.get('FIXEDH') else [])+[f],capture_output=True,text=True).stdout.strip().split('\n')[0]
    return i,c,r
with ThreadPoolExecutor(8) as e: res=list(e.map(one,enumerate(out)))
ok=sum(1 for i,c,r in res if c==r); bad=[(i,c,r) for i,c,r in res if r.startswith('InChI') and c!=r]
uns=sum(1 for i,c,r in res if r.startswith('UNSUP'))
print('n',len(res),'ok',ok,'unsup',uns,'bad',len(bad))
for b in bad[:8]: print(b)

if os.environ.get('KEEP_UNSUP'):
    for n,(i,m) in enumerate(out):
        if res[n][2].startswith('UNSUP'): open(os.environ['KEEP_UNSUP']+f'/un_{i}.mol','w').write(m)
