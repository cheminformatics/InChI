import sys,subprocess,os
sys.path.insert(0,'/tmp/claude-1000/s/433968546646/scratchpad')
import smi
def cinchi(sm,isos):
    m=smi.molfile(sm,0)
    lines=m.split('\n')
    # M  ISO lines: up to 8 per line
    items=list(isos.items())
    extra=[]
    for i in range(0,len(items),8):
        ch=items[i:i+8]
        extra.append("M  ISO%3d"%len(ch)+"".join("%4d%4d"%(a,w) for a,w in ch))
    m=m.replace("M  END","\n".join(extra)+"\nM  END")
    open(smi.S+'/s.mol','w').write(m)
    if os.path.exists(smi.S+'/so.txt'): os.remove(smi.S+'/so.txt')
    subprocess.run(['/home/sitzmann/auto/InChI/build-test/bin/inchi-1',smi.S+'/s.mol',smi.S+'/so.txt','-AuxNone','-NoLabels'],capture_output=True)
    c=[l.strip() for l in open(smi.S+'/so.txt') if l.startswith('InChI')]
    return c[0] if c else '?'
if __name__=="__main__":
    sm=sys.argv[1]
    for spec in sys.argv[2:]:
        isos={int(k):int(v) for k,v in (p.split(':') for p in spec.split(','))}
        print(spec,cinchi(sm,isos))

def withD(sm,dlist,seed=0):
    """dlist: list of (heavy atom 1-based, 'D'|'T'|'H')"""
    m=smi.molfile(sm,seed).split('\n')
    na,nb=int(m[3][:3]),int(m[3][3:6])
    atoms=m[4:4+na]; bonds=m[4+na:4+na+nb]; rest=m[4+na+nb:]
    for k,(h,el) in enumerate(dlist):
        atoms.append("    0.0000    0.0000    0.0000 %-3s 0  0  0  0  0  0  0  0  0  0  0  0"%el)
        bonds.append("%3d%3d  1  0"%(h,na+k+1))
    hdr=m[:3]+["%3d%3d"%(na+len(dlist),nb+len(dlist))+m[3][6:]]
    open(smi.S+'/s.mol','w').write("\n".join(hdr+atoms+bonds+rest))
    if os.path.exists(smi.S+'/so.txt'): os.remove(smi.S+'/so.txt')
    subprocess.run(['/home/sitzmann/auto/InChI/build-test/bin/inchi-1',smi.S+'/s.mol',smi.S+'/so.txt','-AuxNone','-NoLabels'],capture_output=True)
    c=[l.strip() for l in open(smi.S+'/so.txt') if l.startswith('InChI')]
    return c[0] if c else '?'

def withD(sm,dlist,seed=0):
    """dlist: list of (heavy atom 1-based, 'D'|'T'|'H')"""
    m=smi.molfile(sm,seed).split('\n')
    na,nb=int(m[3][:3]),int(m[3][3:6])
    atoms=m[4:4+na]; bonds=m[4+na:4+na+nb]; rest=m[4+na+nb:]
    for k,(h,el) in enumerate(dlist):
        atoms.append("    0.0000    0.0000    0.0000 %-3s 0  0  0  0  0  0  0  0  0  0  0  0"%el)
        bonds.append("%3d%3d  1  0"%(h,na+k+1))
    hdr=m[:3]+["%3d%3d"%(na+len(dlist),nb+len(dlist))+m[3][6:]]
    open(smi.S+'/s.mol','w').write("\n".join(hdr+atoms+bonds+rest))
    if os.path.exists(smi.S+'/so.txt'): os.remove(smi.S+'/so.txt')
    subprocess.run(['/home/sitzmann/auto/InChI/build-test/bin/inchi-1',smi.S+'/s.mol',smi.S+'/so.txt','-AuxNone','-NoLabels'],capture_output=True)
    c=[l.strip() for l in open(smi.S+'/so.txt') if l.startswith('InChI')]
    return c[0] if c else '?'

def withD(sm,dlist,seed=0):
    """dlist: list of (heavy atom 1-based, 'D'|'T'|'H')"""
    m=smi.molfile(sm,seed).split('\n')
    na,nb=int(m[3][:3]),int(m[3][3:6])
    atoms=m[4:4+na]; bonds=m[4+na:4+na+nb]; rest=m[4+na+nb:]
    for k,(h,el) in enumerate(dlist):
        atoms.append("    0.0000    0.0000    0.0000 %-3s 0  0  0  0  0  0  0  0  0  0  0  0"%el)
        bonds.append("%3d%3d  1  0"%(h,na+k+1))
    hdr=m[:3]+["%3d%3d"%(na+len(dlist),nb+len(dlist))+m[3][6:]]
    open(smi.S+'/s.mol','w').write("\n".join(hdr+atoms+bonds+rest))
    if os.path.exists(smi.S+'/so.txt'): os.remove(smi.S+'/so.txt')
    subprocess.run(['/home/sitzmann/auto/InChI/build-test/bin/inchi-1',smi.S+'/s.mol',smi.S+'/so.txt','-AuxNone','-NoLabels'],capture_output=True)
    c=[l.strip() for l in open(smi.S+'/so.txt') if l.startswith('InChI')]
    return c[0] if c else '?'
