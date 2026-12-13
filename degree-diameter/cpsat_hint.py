import sys,os,json,time
sys.path.insert(0,os.path.dirname(__file__))
from s6 import read_s6
from ortools.sat.python import cp_model
path,D,sec=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
hint=json.load(open(sys.argv[4]))['c'] if len(sys.argv)>4 else None
n,edges=read_s6(path)
adj=[[] for _ in range(n)]
for a,b in edges: adj[a].append(b); adj[b].append(a)
slack=[D-len(adj[v]) for v in range(n)]
model=cp_model.CpModel(); c=[]
for v in range(n):
    ub=min(slack[w] for w in adj[v])
    x=model.NewIntVar(0,ub,f'c{v}'); c.append(x)
    if hint: model.AddHint(x,hint[v])
for v in range(n): model.Add(sum(c[w] for w in adj[v])<=slack[v])
model.Maximize(sum(c))
solver=cp_model.CpSolver()
solver.parameters.max_time_in_seconds=float(sec)
solver.parameters.num_search_workers=8
solver.parameters.log_search_progress=True
st=solver.Solve(model)
print(solver.StatusName(st),'added',sum(solver.Value(x) for x in c) if st in (4,3) else None,'bound',solver.BestObjectiveBound())
if st in (4,3):
    json.dump({'file':path,'D':D,'n':n,'added':sum(solver.Value(x) for x in c),'c':[solver.Value(x) for x in c]},open('/home/hatch/workspace/research/degree-diameter/cpsat-best.json','w'))
