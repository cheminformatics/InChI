import random,sys
rnd=random.Random(int(sys.argv[1]))
val={'C':4,'N':3,'O':2,'S':2}
out=set()
while len(out)<int(sys.argv[2]):
    n=rnd.randint(3,8)
    els=[rnd.choice("CCCCNNOOS") for _ in range(n)]
    used=[0]*n
    bonds=[]
    # random tree
    for i in range(1,n):
        j=rnd.randrange(i)
        bonds.append([j,i,1]); used[i]+=1; used[j]+=1
    if any(used[i]>val[els[i]] for i in range(n)): continue
    # maybe ring closure
    if rnd.random()<0.4 and n>=4:
        a,b=rnd.sample(range(n),2)
        if not any({x[0],x[1]}=={a,b} for x in bonds):
            bonds.append([a,b,1]); used[a]+=1; used[b]+=1
            if used[a]>val[els[a]] or used[b]>val[els[b]]: continue
    # upgrade some bonds
    for bd in bonds:
        if rnd.random()<0.35:
            a,b,_=bd
            if used[a]<val[els[a]] and used[b]<val[els[b]]:
                bd[2]=2; used[a]+=1; used[b]+=1
    # emit SMILES via DFS with ring closure
    adj={i:[] for i in range(n)}
    for k,(a,b,o) in enumerate(bonds):
        adj[a].append((b,o,k)); adj[b].append((a,o,k))
    seen=set(); ringc={}; cnt=[0]
    def dfs(u,pk):
        seen.add(u)
        s=els[u]
        for (v,o,k) in adj[u]:
            if k==pk: continue
            if v in seen:
                if k not in ringc:
                    cnt[0]+=1; ringc[k]=cnt[0]; s+=("=" if o==2 else "")+str(cnt[0])
                else: s+=("=" if o==2 else "")+str(ringc[k])
        for (v,o,k) in adj[u]:
            if k==pk or v in seen: continue
            if k in ringc: continue
            sub=dfs(v,k)
            s+="("+("=" if o==2 else "")+sub+")"
        return s
    smi_=dfs(0,-1)
    out.add(smi_)
open(sys.argv[3],'w').write("\n".join(sorted(out))+"\n")
