import sys,subprocess,os,random
sys.path.insert(0,'/tmp/claude-1000/s/433968546646/scratchpad')
import smi
def mk(sm,dl,isos):
    m=smi.molfile(sm,0).split('\n')
    na,nb=int(m[3][:3]),int(m[3][3:6])
    atoms=m[4:4+na]; bonds=m[4+na:4+na+nb]; rest=m[4+na+nb:]
    for k,(h,el) in enumerate(dl):
        atoms.append("    0.0000    0.0000    0.0000 %-3s 0  0  0  0  0  0  0  0  0  0  0  0"%el)
        bonds.append("%3d%3d  1  0"%(h,na+k+1))
    items=list(isos.items()); extra=[]
    for i in range(0,len(items),8):
        ch=items[i:i+8]; extra.append("M  ISO%3d"%len(ch)+"".join("%4d%4d"%(a,w) for a,w in ch))
    rest=[r for r in rest if r!='M  END']+extra+['M  END']
    hdr=m[:3]+["%3d%3d"%(na+len(dl),nb+len(dl))+m[3][6:]]
    open(smi.S+'/s.mol','w').write("\n".join(hdr+atoms+bonds+rest))
def c():
    if os.path.exists(smi.S+'/so.txt'): os.remove(smi.S+'/so.txt')
    subprocess.run(['/home/sitzmann/auto/InChI/build-test/bin/inchi-1',smi.S+'/s.mol',smi.S+'/so.txt','-AuxNone','-NoLabels'],capture_output=True)
    r=[l.strip() for l in open(smi.S+'/so.txt') if l.startswith('InChI')]
    return r[0] if r else '?'
def r():
    return subprocess.run(['/home/sitzmann/auto/InChI/rust/target/release/inchi-simple',smi.S+'/s.mol'],capture_output=True,text=True).stdout.split('\n')[0]
if __name__=="__main__":
    rnd=random.Random(int(sys.argv[2]))
    bad=ok=ref=0
    for sm in open(sys.argv[1]).read().split():
        atoms,bonds=smi.parse(sm)
        els=[a[0] for a in atoms]
        carb=[i+1 for i,e in enumerate(els) if e=='C']
        if not carb: continue
        hv=[i for i,e in enumerate(els) if e in ('C','N','O')]
        for t in range(3):
            dl=[(rnd.choice(carb),rnd.choice('DDT')) for _ in range(rnd.randint(1,3))]
            isos={}
            if rnd.random()<0.4:
                i=rnd.choice(hv); isos[i+1]={'C':13,'N':15,'O':18}[els[i]]
            mk(sm,dl,isos)
            cc=c(); rr=r()
            if rr.startswith('UNS') or rr.startswith('ERR'): ref+=1
            elif cc==rr: ok+=1
            else:
                bad+=1; print('BAD',sm,dl,isos,'\n C:',cc,'\n R:',rr)
    print('bad',bad,'ok',ok,'ref',ref)
