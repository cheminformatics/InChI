import random,sys
rnd=random.Random(int(sys.argv[1]))
ends=["C={0}","N={0}","C(={0})","C1CCC(CC1)={0}","C1CCCC1={0}","C1=CC=CC=C1","C1=CC=CN=C1","C(=O)","C(=N{1})","C1CC(=C2){0}CC1"]
subs=["C","CC","O","N","C(=O)O","C(=O)N","[NH3+]","C(=O)[O-]","F","Cl","C#N","OC","C(C)O","C(F)(F)F","N(C)C","C=C","C1=CC=CC=C1","S(=O)(=O)C","C(=N)N","C1CC1"]
cores=["{0}/C=C/{1}","{0}C(={2}C{1})C","{0}C=NN{1}","{0}C=NO","{0}C=N{1}","{0}C(C)=NO","{0}C(C)=NN{1}","C1CCC(=C{0}{1})CC1","C1CCC(CC1)=C{0}","{0}C=CC=C{1}","{0}C=C(C)C=C{1}","{0}N=NC{1}","{0}C(N)=NC{1}","{0}C(O)=NC{1}","C(={0}){1}","{0}C=C1CCC(CC1)C{1}","{0}C=CC(=O)N{1}","{0}OC=C{1}","{0}C=CN{1}"]
out=[]
for _ in range(int(sys.argv[2])):
    c=rnd.choice(cores)
    s=c
    for i in range(3):
        s=s.replace("{%d}"%i,rnd.choice(subs))
    out.append(s)
open(sys.argv[3],'w').write("\n".join(out)+"\n")
