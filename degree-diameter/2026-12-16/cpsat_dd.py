import sys
from ortools.sat.python import cp_model
N=int(sys.argv[1]); D=8; secs=float(sys.argv[2])
m=cp_model.CpModel()
x={}
for i in range(N):
    for j in range(i+1,N):
        x[i,j]=m.NewBoolVar(f"x{i}_{j}")
def E(i,j):
    if i==j: return None
    return x[min(i,j),max(i,j)]
for i in range(N):
    m.Add(sum(E(i,j) for j in range(N) if j!=i)<=D)
# hint
try:
    rows=[l.strip() for l in open('/home/hatch/workspace/research/dd82/init58.txt')]
    for i in range(min(N,len(rows))):
        for j in range(i+1,min(N,len(rows))):
            m.AddHint(x[i,j],int(rows[i][j]))
except Exception as e: print(e)
for i in range(N):
    for j in range(i+1,N):
        terms=[x[i,j]]
        for k in range(N):
            if k in (i,j): continue
            y=m.NewBoolVar(f"y{i}_{j}_{k}")
            m.AddBoolAnd([E(i,k),E(j,k)]).OnlyEnforceIf(y)
            m.AddBoolOr([E(i,k).Not(),E(j,k).Not()]).OnlyEnforceIf(y.Not())
            terms.append(y)
        m.Add(sum(terms)>=1)
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=secs; s.parameters.num_search_workers=8
s.parameters.log_search_progress=True
st=s.Solve(m); print(s.StatusName(st))
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    adj=[[0]*N for _ in range(N)]
    for (i,j),v in x.items():
        if s.Value(v): adj[i][j]=adj[j][i]=1
    open(f'/home/hatch/workspace/research/dd82/win{N}.txt','w').write('\n'.join(''.join(map(str,r)) for r in adj)+'\n')
    print('saved',N)
