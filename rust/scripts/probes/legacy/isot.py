import sys,subprocess,os,random
sys.path.insert(0,'/tmp/claude-1000/s/433968546646/scratchpad')
import smi, iso
def rust():
    return subprocess.run(['/home/sitzmann/auto/InChI/rust/target/release/inchi-simple',smi.S+'/s.mol'],capture_output=True,text=True).stdout.split('\n')[0]
masses={'C':[11,13,14],'N':[14,15],'O':[16,17,18],'F':[19],'S':[32,33,34,36],'Cl':[35,37],'Br':[79,81]}
base={'C':12,'N':14,'O':16,'S':32,'Cl':35,'Br':79,'F':19}
def run(sm,seed,k):
    rnd=random.Random(seed)
    atoms,bonds=smi.parse(sm)
    cand=[i for i,a in enumerate(atoms) if a[0] in masses] if isinstance(atoms[0],tuple) else []
    return None
if __name__=="__main__":
    f=sys.argv[1]; bad=0;ref=0;ok=0
    rnd=random.Random(5)
    for sm in open(f).read().split():
        atoms,bonds=smi.parse(sm)
        els=[a[0] if isinstance(a,(tuple,list)) else a for a in atoms]
        cand=[i for i,e in enumerate(els) if e in ('C','N','O','S','Cl','Br')]
        if not cand: continue
        for t in range(3):
            k=rnd.randint(1,min(3,len(cand)))
            sel=rnd.sample(cand,k)
            isos={}
            for i in sel:
                e=els[i]
                isos[i+1]=rnd.choice([m for m in masses[e]]+[base[e]])
            c=iso.cinchi(sm,isos)
            r=rust()
            if r.startswith('UNS'): ref+=1
            elif c==r: ok+=1
            else:
                bad+=1; print('BAD',sm,isos,'\n C:',c,'\n R:',r)
    print('bad',bad,'ok',ok,'ref',ref)
