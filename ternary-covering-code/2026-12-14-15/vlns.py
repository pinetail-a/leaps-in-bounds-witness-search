import itertools, random, sys, time
from ortools.sat.python import cp_model

n,R,target,secs=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4])
seedfile=sys.argv[5] if len(sys.argv)>5 else None
rng=random.Random(12345)
words=list(itertools.product(range(3),repeat=n))
idx={w:i for i,w in enumerate(words)}
ball=[]
for w in words:
    b=[]
    for d in range(R+1):
        for pos in itertools.combinations(range(n),d):
            for deltas in itertools.product([1,2],repeat=d):
                v=list(w)
                for p,dl in zip(pos,deltas): v[p]=(v[p]+dl)%3
                b.append(idx[tuple(v)])
    ball.append(b)
covers=[[] for _ in words]  # word -> codewords covering it
for c in range(len(words)):
    for y in ball[c]: covers[y].append(c)

if seedfile:
    code=[idx[tuple(int(ch) for ch in l.strip())] for l in open(seedfile) if l.strip() and not l.startswith('#')]
else:
    code=[rng.randrange(len(words)) for _ in range(target+1)]
print('start code',len(code),flush=True)

def uncovered(code):
    cov=[0]*len(words)
    for c in code:
        for y in ball[c]: cov[y]+=1
    return cov,[i for i,v in enumerate(cov) if v==0]

cov,unc=uncovered(code)
print('start uncovered',len(unc),flush=True)
best=(len(unc),len(code)); bestcode=list(code)
t0=time.time(); it=0; improved=0
while time.time()-t0<secs:
    it+=1
    # destroy k codewords: mix strategies
    k=rng.choice([3,4,4,5,5,6])
    k=min(k,len(code))
    strat=rng.random()
    if strat<0.4:
        removed=rng.sample(code,k)
    elif strat<0.7:
        # low unique coverage
        uniq={c:sum(1 for y in ball[c] if cov[y]==1) for c in code}
        removed=sorted(code,key=lambda c:uniq[c]+rng.random()*5)[:k]
    else:
        # clustered: pick random word, nearest codewords
        u=rng.choice(unc) if unc else rng.randrange(len(words))
        removed=sorted(code,key=lambda c:sum(a!=b for a,b in zip(words[c],words[u]))+rng.random())[:k]
    rest=[c for c in code if c not in removed]
    cov2,unc2=uncovered(rest)
    # exact repair with <= k-1 if code size > target else <=k, minimizing uncovered then size
    budget=k-1 if len(code)>target else k
    cand=sorted({c for y in unc2 for c in covers[y]} - set(rest))
    m=cp_model.CpModel()
    x={c:m.NewBoolVar(f"x{c}") for c in cand}
    for c in removed:
        if c in x: m.AddHint(x[c],1)
    slack={}
    for y in unc2:
        s=m.NewBoolVar(f"s{y}"); slack[y]=s
        m.Add(sum(x[c] for c in covers[y] if c in x)+s>=1)
    m.Add(sum(x.values())<=budget)
    m.Minimize(1000*sum(slack.values())+sum(x.values()))
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=2.0
    solver.parameters.num_search_workers=8
    st=solver.Solve(m)
    if st not in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        continue
    newcode=rest+[c for c in cand if solver.Value(x[c])]
    cov3,unc3=uncovered(newcode)
    # accept if better (size, uncovered) or equal size fewer uncovered, or sideways occasionally
    if (len(unc3),len(newcode))<(len(unc),len(code)) or (len(newcode)==len(code) and len(unc3)==len(unc) and rng.random()<0.3):
        code,cov,unc=newcode,cov3,unc3; improved+=1
        print(f"it {it} k={k} size={len(code)} unc={len(unc)} status={solver.StatusName(st)}",flush=True)
        if (len(unc),len(code))<best:
            best=(len(unc),len(code)); bestcode=list(code)
            with open(f'vlns-best-{n}-{R}.txt','w') as f:
                f.write(f"# size={len(code)} uncovered={len(unc)}\n")
                for c in code: f.write(''.join(map(str,words[c]))+'\n')
        if len(code)<=target and len(unc)==0:
            print('WIN'); break
print('done iters',it,'improved',improved,'best',best)
