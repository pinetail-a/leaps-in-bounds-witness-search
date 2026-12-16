import random, math, time, sys
S0=set(int(x)//2 for x in open('/home/hatch/workspace/proactivity/admissible-probe-2026-12-16/best.txt').read().split())
def primes(n):
    s=[True]*(n+1);o=[]
    for i in range(2,n+1):
        if s[i]:
            o.append(i)
            for j in range(i*i,n+1,i): s[j]=False
    return [p for p in o if p>2]
P=primes(343); N=1170
counts={p:[0]*p for p in P}; zeros={}
for x in S0:
    for p in P: counts[p][x%p]+=1
for p in P: zeros[p]=sum(1 for c in counts[p] if c==0)
def viol(): return [p for p in P if zeros[p]==0]
print('start',viol(),flush=True)
# exhaustive 1-swap using delta on zeros
best=9; sols=[]
ins=[x for x in range(N) if x not in S0]
for out in sorted(S0):
    for inn in ins:
        v=0
        for p in P:
            ro,ri=out%p,inn%p
            if ro==ri:
                if zeros[p]==0: v+=1
                continue
            z=zeros[p]-(1 if counts[p][ri]==0 else 0)+(1 if counts[p][ro]==1 else 0)
            if z==0: v+=1
            if v>best: break
        if v<best: best=v; sols=[(out,inn)]
        elif v==best: sols.append((out,inn))
print('best 1-swap violating',best,'count',len(sols),sols[:5],flush=True)
# weighted SA from S0: penalty sum_p f(zeros) + big*violations; f(0)=10,f(1)=1,f(2)=0.3...
w={0:10.0,1:1.0,2:0.3,3:0.1}
def pen(): return sum(w.get(zeros[p],0.0) for p in P)
rng=random.Random(7); S=set(S0); cur=pen(); bestpen=cur; bestS=set(S)
start=time.time(); budget=90
it=0
while time.time()-start<budget:
    it+=1
    T=0.15*(1-(time.time()-start)/budget)+0.005
    # bias: pick out from a residue class with count 1 for a violating/near prime sometimes
    out=rng.choice(tuple(S)); inn=rng.randrange(N)
    if inn in S: continue
    delta=0.0
    for p in P:
        ro,ri=out%p,inn%p
        if ro==ri: continue
        z=zeros[p]; z2=z-(1 if counts[p][ri]==0 else 0)+(1 if counts[p][ro]==1 else 0)
        delta+=w.get(z2,0.0)-w.get(z,0.0)
    if delta<=0 or rng.random()<math.exp(-delta/T):
        for p in P:
            ro,ri=out%p,inn%p
            if counts[p][ro]==1: zeros[p]+=1
            counts[p][ro]-=1
            if counts[p][ri]==0: zeros[p]-=1
            counts[p][ri]+=1
        S.discard(out); S.add(inn); cur+=delta
        if cur<bestpen-1e-9:
            bestpen=cur; bestS=set(S)
            print(f'{time.time()-start:.0f}s pen={cur:.2f} viol={viol()}',flush=True)
            if not viol():
                open('/home/hatch/workspace/proactivity/admissible-probe-2026-12-16/win.txt','w').write(' '.join(str(2*x) for x in sorted(S))+'\n')
                print('WIN diameter',2*(max(S)-min(S))); sys.exit()
print('done iters',it,'bestpen',bestpen)
