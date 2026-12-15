import random, sys, time
from split_search import score, search

def eval_r(n, rvec):
    l={1:1}; r={1:1}
    for i in range(2,n//2+1):
        u=sum(l[j]*r[i-j] for j in range(1,i))
        rv=max(0,min(u,rvec[i])); l[i]=u-rv; r[i]=rv
    return score(n,l,r)[0]

for n in range(30,36):
    base,(l,r)=search(n)
    rvec={i:r[i] for i in range(2,n//2+1)}
    best=base; bestr=dict(rvec)
    rng=random.Random(12345+n); t0=time.time()
    cur=dict(rvec); curv=base
    it=0
    while time.time()-t0<20:
        it+=1
        cand=dict(cur)
        for _ in range(rng.choice([1,1,2])):
            i=rng.randint(2,n//2)
            cand[i]=max(0,cand[i]+rng.choice([-3,-2,-1,1,2,3]))
            if rng.random()<0.05: cand[i]=0
        v=eval_r(n,cand)
        if v>=curv or rng.random()<0.001:
            cur,curv=cand,v
            if v>best: best,bestr=v,dict(cand)
    print(n,'base',base,'best',best,'iters',it,'r=',[bestr[i] for i in range(2,n//2+1)])
