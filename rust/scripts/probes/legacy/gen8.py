import random,sys
rnd=random.Random(int(sys.argv[1]))
X=["O","N","C","F","Cl","C(=O)O","OC","NC(C)=O","C(C)C","S","C#N","[NH3+]","C(=O)N"]
rings=["C1CCCCC1","C1CCCC1","C1CCOC1","C1CCNCC1","C1COCCO1","C1CC2CCC1C2","C1CCC2CCCCC2C1","C1CC=CCC1","C1C=CCC1","C1CCC(=O)C1","C1CCCCCC1","C1CC1"]
out=set()
while len(out)<int(sys.argv[2]):
    r=rnd.choice(rings)
    # decorate: insert substituent branches after random carbon atoms
    idx=[i for i,ch in enumerate(r) if ch=='C' and (i+1==len(r) or not r[i+1].isalpha() or True)]
    s=r
    k=rnd.randint(1,4)
    pos=sorted(rnd.sample(range(len(r)),min(k,len(r))),reverse=True)
    for p in pos:
        if r[p]=='C' and not (p+1<len(r) and r[p+1] in '=#'):
            # skip positions followed by ring digit-only? branch after atom (and its ring digits)
            q=p+1
            while q<len(s) and s[q].isdigit(): q+=1
            s=s[:q]+"("+rnd.choice(X)+(rnd.choice(["","C","O"]) if rnd.random()<0.3 else "")+")"+s[q:]
    out.add(s)
open(sys.argv[3],'w').write("\n".join(sorted(out))+"\n")
