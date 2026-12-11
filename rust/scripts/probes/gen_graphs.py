import random,sys
rnd=random.Random(int(sys.argv[1]))
val={'C':4,'N':3,'O':2,'S':2,'P':3,'F':1,'Cl':1}
choices=["C"]*6+["N"]*3+["O"]*2+["S","P","F","Cl"]
out=set()
while len(out)<int(sys.argv[2]):
    n=rnd.randint(5,10)
    els=[rnd.choice(choices) for _ in range(n)]
    used=[0]*n; bonds=[]; ok=True
    for i in range(1,n):
        cand=[j for j in range(i) if used[j]<val[els[j]]]
        if not cand or used[i]>=val[els[i]]+0 and False: ok=False;break
        j=rnd.choice(cand)
        bonds.append([j,i,1]); used[i]+=1; used[j]+=1
    if not ok or any(used[i]>val[els[i]] for i in range(n)): continue
    for _ in range(rnd.choice([0,1,1,2])):
        a,b=rnd.sample(range(n),2)
        if used[a]<val[els[a]] and used[b]<val[els[b]] and not any({x[0],x[1]}=={a,b} for x in bonds):
            bonds.append([a,b,1]); used[a]+=1; used[b]+=1
    for bd in bonds:
        if rnd.random()<0.4:
            a,b,_=bd
            if used[a]<val[els[a]] and used[b]<val[els[b]]:
                bd[2]=2; used[a]+=1; used[b]+=1
    adj={i:[] for i in range(n)}
    for k,(a,b,o) in enumerate(bonds):
        adj[a].append((b,o,k)); adj[b].append((a,o,k))
    seen=set(); ringc={}; cnt=[0]
    def dfs(u,pk):
        seen.add(u); s=els[u]
        for (v,o,k) in adj[u]:
            if k==pk: continue
            if v in seen:
                if k not in ringc:
                    cnt[0]+=1; ringc[k]=cnt[0]; s+=("=" if o==2 else "")+str(cnt[0])
                else: s+=("=" if o==2 else "")+str(ringc[k])
        for (v,o,k) in adj[u]:
            if k==pk or v in seen or k in ringc: continue
            s+="("+("=" if o==2 else "")+dfs(v,k)+")"
        return s
    if len(set(1 for _ in [0]))==0: pass
    try:
        sm=dfs(0,-1)
    except RecursionError: continue
    if len(seen)!=n: continue
    out.add(sm)
open(sys.argv[3],'w').write("\n".join(sorted(out))+"\n")
