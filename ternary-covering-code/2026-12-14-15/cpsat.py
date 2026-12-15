import sys, itertools
from ortools.sat.python import cp_model
n,R,M,secs=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4])
words=list(itertools.product(range(3),repeat=n))
idx={w:i for i,w in enumerate(words)}
m=cp_model.CpModel()
x=[m.NewBoolVar(f"x{i}") for i in range(len(words))]
# symmetry: fix first codeword 0...0? translation invariance: yes add constant vector. Fix x[0]=1.
m.Add(x[0]==1)
for w in words:
    ball=[]
    for d in range(R+1):
        for pos in itertools.combinations(range(n),d):
            for deltas in itertools.product([1,2],repeat=d):
                v=list(w)
                for p,dl in zip(pos,deltas): v[p]=(v[p]+dl)%3
                ball.append(idx[tuple(v)])
    m.Add(sum(x[i] for i in ball)>=1)
m.Add(sum(x)<=M)
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=secs; s.parameters.num_search_workers=8
s.parameters.log_search_progress=True
st=s.Solve(m)
print("status",st,s.StatusName(st))
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    for i,w in enumerate(words):
        if s.Value(x[i]): print(''.join(map(str,w)))
