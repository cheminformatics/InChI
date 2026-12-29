#!/usr/bin/env python3
"""Synthetic isotope test 2: label 1-3 random heavy atoms with a mass shift and compare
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
MUT=os.environ.get('MUT','chg')
def mod(rec):
    """MUT=chg: put a charge on 1-2 random heavy atoms; MUT=bond: change the order of 1-2 random bonds (single/double/triple)"""
    L=rec.decode('latin1').split('\n')
    if len(L)<5 or 'V2000' not in L[3]: return None
    na=int(L[3][0:3]); nb=int(L[3][3:6])
    atoms=L[4:4+na]; bonds=L[4+na:4+na+nb]; rest=L[4+na+nb:]
    if any(l.startswith('M  ISO') or l.startswith('M  CHG') for l in rest): return None
    if nb==0: return None
    k=next((j for j,l in enumerate(rest) if l.startswith('M  END')),None)
    if k is None: return None
    if MUT=='chg':
        el=[a[31:34].strip() for a in atoms]
        heavy=[i for i in range(na) if el[i] not in ('H','D','T')]
        pick=random.sample(heavy,min(len(heavy),random.randint(1,2)))
        ch=[f'{i+1:4d}{random.choice([-1,1]):4d}' for i in pick]
        extra=[f'M  CHG{len(ch):3d}'+''.join(ch)]
        return '\n'.join(L[:4+na+nb]+rest[:k]+extra+rest[k:])
    if MUT=='elem':
        # replace the element of 1-2 heavy atoms (tautomer and charge rules depend on it)
        el=[x[31:34].strip() for x in atoms]
        heavy=[i for i in range(na) if el[i] not in ('H','D','T')]
        for i in random.sample(heavy,min(len(heavy),random.randint(1,2))):
            e=random.choice(['N','O','S','P','C','Cl','Se','B','Si'])
            atoms[i]=atoms[i][:31]+f'{e:<3}'+atoms[i][34:]
        return '\n'.join(L[:4]+atoms+bonds+rest)
    if MUT=='wedge':
        # flip, add or drop wedge marks on 1-3 bonds
        pick=random.sample(range(nb),min(nb,random.randint(1,3)))
        for j in pick:
            o=bonds[j]
            if int(o[6:9])!=1: continue
            bonds[j]=o[:9]+f'{random.choice([0,1,6,1,6]):3d}'+o[12:]
        return '\n'.join(L[:4+na]+bonds+rest)
    pick=random.sample(range(nb),min(nb,random.randint(1,2)))
    for j in pick:
        o=bonds[j]
        bonds[j]=o[:6]+f'{random.choice([1,2,2,3]):3d}'+o[9:]
    return '\n'.join(L[:4+na]+bonds+rest)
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
if os.environ.get('KEEP'):
    for n,(i,m) in enumerate(out):
        if any(b[0]==i for b in bad): open(os.environ['KEEP']+f'/bad_{i}.mol','w').write(m)
