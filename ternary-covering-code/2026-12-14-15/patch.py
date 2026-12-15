import itertools,sys
from ortools.sat.python import cp_model
n,R=int(sys.argv[1]),int(sys.argv[2]); G=[list(map(int,l.strip())) for l in sys.argv[3].split(';')]
k=len(G)
words=list(itertools.product(range(3),repeat=n)); idx={w:i for i,w in enumerate(words)}
code=set()
for coef in itertools.product(range(3),repeat=k):
    code.add(tuple(sum(coef[i]*G[i][j] for i in range(k))%3 for j in range(n)))
def ball(w):
    out=[]
    for d in range(R+1):
        for pos in itertools.combinations(range(n),d):
            for deltas in itertools.product([1,2],repeat=d):
                v=list(w)
                for p,dl in zip(pos,deltas): v[p]=(v[p]+dl)%3
                out.append(tuple(v))
    return out
cov=set()
for c in code: cov.update(ball(c))
unc=[w for w in words if w not in cov]
print('code',len(code),'uncovered',len(unc))
cand=sorted({c for y in unc for c in ball(y)})
m=cp_model.CpModel(); x={c:m.NewBoolVar(str(c)) for c in cand}
for y in unc:
    m.Add(sum(x[c] for c in ball(y) if c in x)>=1)
m.Minimize(sum(x.values()))
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=30; s.parameters.num_search_workers=8
st=s.Solve(m); print(s.StatusName(st),'patch',s.ObjectiveValue() if st in (4,3) else None,'total',len(code)+(s.ObjectiveValue() if st in (4,3) else 0))
