import itertools,sys
fn=sys.argv[1]; n,R=6,1
code=[l.strip() for l in open(fn) if l.strip() and not l.startswith('#')]
words=[''.join(p) for p in itertools.product('012',repeat=n)]
idx={w:i for i,w in enumerate(words)}
ball=[]
for w in words:
    m=0
    for v in words:
        if sum(a!=b for a,b in zip(w,v))<=R: m|=1<<idx[v]
    ball.append(m)
full=(1<<len(words))-1
cov=0
for c in code: cov|=ball[idx[c]]
unc=[words[i] for i in range(len(words)) if not (cov>>i)&1]
print('code',len(code),'uncovered',unc)
# 1-swap exhaustive
best=(len(unc),None)
for ci in range(len(code)):
    base=0
    for j,c in enumerate(code):
        if j!=ci: base|=ball[idx[c]]
    for w in words:
        u=bin(full & ~(base|ball[idx[w]])).count('1')
        if u<best[0]: best=(u,(ci,w))
print('1-swap best',best)
# 2-swap: candidates = words covering at least one uncovered
cand=[w for w in words if any(sum(a!=b for a,b in zip(w,u))<=R for u in unc)]
print('candidates',len(cand))
best2=(len(unc),None)
for ci,cj in itertools.combinations(range(len(code)),2):
    base=0
    for j,c in enumerate(code):
        if j not in (ci,cj): base|=ball[idx[c]]
    for a,b in itertools.combinations(cand,2):
        u=bin(full & ~(base|ball[idx[a]]|ball[idx[b]])).count('1')
        if u<best2[0]:
            best2=(u,(ci,cj,a,b)); print('2-swap',best2)
            if u==0: sys.exit()
print('2-swap best',best2)
