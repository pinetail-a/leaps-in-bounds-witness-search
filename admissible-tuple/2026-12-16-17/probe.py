import random, re, time, math, sys
txt=open('/home/hatch/workspace/research/leaps-in-bounds/certificates/admissible-tuple/admissible-tuple-343-upper-2340.yml').read()
data=txt.split('data: |')[1].split('submitted_by')[0]
orig=[int(x)//2 for x in re.findall(r'\d+',data)]
assert len(orig)==343 and max(orig)==1170, (len(orig),max(orig))
# primes <=343
def primes(n):
    s=[True]*(n+1); out=[]
    for i in range(2,n+1):
        if s[i]:
            out.append(i)
            for j in range(i*i,n+1,i): s[j]=False
    return out
P=[p for p in primes(343) if p>2]  # scaled by 1/2, p=2 auto in original even coords
N=1170  # positions 0..1169 => diameter <=2338
def violations(S):
    v=[]
    for p in P:
        seen=set(x%p for x in S)
        if len(seen)==p: v.append(p)
    return v
print('orig scaled violations (should be [] except maybe?)', violations(orig), flush=True)
# counts[p][r]
best_global=999; best_set=None
start=time.time(); budget=float(sys.argv[1]) if len(sys.argv)>1 else 120
trial=0
while time.time()-start<budget:
    trial+=1
    rng=random.Random(1000+trial)
    S=set(orig); S.discard(1170)
    # add random missing
    cand=[x for x in range(N) if x not in S]
    S.add(rng.choice(cand))
    # occasionally perturb: swap m random
    m=rng.choice([0,0,5,10,20,40])
    for _ in range(m):
        out=rng.choice(tuple(S)); inn=rng.randrange(N)
        if inn not in S: S.discard(out); S.add(inn)
    counts={p:[0]*p for p in P}
    for x in S:
        for p in P: counts[p][x%p]+=1
    def pen():
        return sum(1 for p in P if all(c>0 for c in counts[p]))
    cur=pen(); best=cur; bestS=set(S)
    T0=0.5
    iters=60000
    for it in range(iters):
        if cur==0: break
        T=T0*(1-it/iters)+0.01
        out=rng.choice(tuple(S)); inn=rng.randrange(N)
        if inn in S: continue
        # delta
        delta=0
        for p in P:
            ro,ri=out%p,inn%p
            if ro==ri: continue
            c=counts[p]
            before=1 if all(v>0 for v in c) else 0
            # after: ro decreases, ri increases
            # all>0 after iff before-ish: only ro can become 0; ri was maybe 0
            zeros=sum(1 for v in c if v==0)
            z2=zeros - (1 if c[ri]==0 else 0) + (1 if c[ro]==1 else 0)
            after=1 if z2==0 else 0
            delta+=after-before
        if delta<=0 or rng.random()<math.exp(-delta/T):
            for p in P:
                counts[p][out%p]-=1; counts[p][inn%p]+=1
            S.discard(out); S.add(inn); cur+=delta
            if cur<best: best=cur; bestS=set(S)
    print(f'trial {trial} perturb={m} best_violating_primes={best} elapsed={time.time()-start:.0f}s', flush=True)
    if best<best_global:
        best_global=best; best_set=bestS
        open('/home/hatch/workspace/proactivity/admissible-probe-2026-12-16/best.txt','w').write(' '.join(str(2*x) for x in sorted(best_set))+'\n')
        print('  new global best',best,'violating',violations(best_set), flush=True)
    if best_global==0:
        print('WIN diameter',2*max(best_set)); break
print('FINAL best violating primes',best_global, violations(best_set) if best_set else None)
