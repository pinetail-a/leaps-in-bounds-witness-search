import sys
from ortools.sat.python import cp_model
R=int(sys.argv[1]); seed=open(sys.argv[2]).read().strip(); N=int(sys.argv[3]); secs=float(sys.argv[4])
m=cp_model.CpModel()
x=[None]+[m.NewIntVar(0,R-1,f'x{i}') for i in range(1,N+1)]
for i,ch in enumerate(seed[:N],1): m.AddHint(x[i],int(ch))
for z in range(2,N+1):
    for a in range(1,z//2+1):
        b=z-a
        # not all equal: boolean per color? use AddForbiddenAssignments on (xa,xb,xz) diagonal
        m.AddForbiddenAssignments([x[a],x[b],x[z]],[(c,c,c) for c in range(R)])
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=secs; s.parameters.num_search_workers=1
s.parameters.log_search_progress=False
st=s.Solve(m)
print('status',st)
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    out=''.join(str(s.Value(x[i])) for i in range(1,N+1))
    open(sys.argv[5],'w').write(out+'\n'); print('found',N)
