import sys,time
from ortools.sat.python import cp_model
s=open('/home/hatch/workspace/research/leaps-in-bounds/certificates/van-der-waerden/van-der-waerden-9-4-lower-32239.txt').read().strip()
N=len(s)+2  # target length 32240 -> bound 32241? coloring length L gives W>=L+1; current 32238 -> 32239. target 32239 length
N=len(s)+1
W=int(sys.argv[1]); secs=float(sys.argv[2]); side=sys.argv[3] if len(sys.argv)>3 else 'end'
base=[int(ch) for ch in s]+[0]
free=set(range(N-W,N)) if side=='end' else set(range(W))
free.add(N-1)  # appended position must be free, else APs ending there escape constraints
m=cp_model.CpModel()
x={}
for i in free:
    for c in range(9):
        x[i,c]=m.NewBoolVar(f"x{i}_{c}")
    m.Add(sum(x[i,c] for c in range(9))==1)
    if i<len(s): m.AddHint(x[i,base[i]],1)
clauses=0
for d in range(1,(N-1)//3+1):
    for a in range(N-3*d):
        pts=[a,a+d,a+2*d,a+3*d]
        fpts=[p for p in pts if p in free]
        if not fpts: continue
        fixed=[base[p] for p in pts if p not in free]
        if len(set(fixed))>1: continue
        if fixed:
            c=fixed[0]
            m.Add(sum(x[p,c] for p in fpts)<=len(fpts)-1); clauses+=1
        else:
            for c in range(9):
                m.Add(sum(x[p,c] for p in fpts)<=3); clauses+=1
print('N',N,'W',W,'clauses',clauses,flush=True)
solver=cp_model.CpSolver(); solver.parameters.max_time_in_seconds=secs; solver.parameters.num_search_workers=8
solver.parameters.log_search_progress=True
st=solver.Solve(m)
print(solver.StatusName(st))
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    out=list(base)
    for i in free:
        out[i]=[c for c in range(9) if solver.Value(x[i,c])][0]
    open(f'/home/hatch/workspace/research/vdw/win-9-4-{N}.txt','w').write(''.join(map(str,out))+'\n')
    print('saved length',N)
