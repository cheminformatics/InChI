import random,sys
rnd=random.Random(int(sys.argv[1]))
T=["C1=CC=C({0})N=C1{1}","C1=CC(=O)C=CN1{0}","C1=NC=C({0})N1{1}","C1=NN=C({0})N1{1}","N1=NN=C({0})N1{1}","N1N=C({0})C=C1{1}","C1=CN=C({0})N=C1{1}","C1(=O)NC=CC=C1{0}","C1(=O)C=CNC=N1{0}","C1(=O)NC(=O)C=CN1{0}","C1=NC2=C(N1)C(=O)NC=N2{0}","C1=NC2=C(N1)N=CN=C2{0}","C1(=S)NC=CN1{0}","C1(=S)SC=CN1{0}","C1=C({0})NC(=O)N1{1}","C1=C({0})OC(=N)N1{1}","N1C=NC(=O)C({0})=C1{1}","C1(=O)C({0})=CN=CN1{1}","C1=C({0})C(=O)NC=C1{1}","C1C({0})=NN=C(O1){1}","C1=NC(=N)C=C({0})N1{1}","C1(N)=NC=CC({0})=N1{1}"]
S_=["O","N","S","C","CC","Cl","C(=O)O","C(=O)N","N(C)C","OC","NC(C)=O","C(=N)N","[H]","F","C#N","S(=O)(=O)N","N=C","C=O","C(=O)C","[O-]","C=C"]
S_=[x for x in S_ if x!="[H]"]
out=set()
while len(out)<int(sys.argv[2]):
    t=rnd.choice(T)
    s=t.format(rnd.choice(S_),rnd.choice(S_))
    out.add(s)
open(sys.argv[3],'w').write("\n".join(sorted(out))+"\n")
