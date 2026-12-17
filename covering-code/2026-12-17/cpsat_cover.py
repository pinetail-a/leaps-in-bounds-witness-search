import sys, itertools
from ortools.sat.python import cp_model
q,n,R,M,secs=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5])
hintfile=sys.argv[6] if len(sys.argv)>6 else None
words=list(itertools.product(range(q),repeat=n))
idx={w:i for i,w in enumerate(words)}
m=cp_model.CpModel()
x=[m.NewBoolVar(f"x{i}") for i in range(len(words))]
m.Add(x[0]==1)  # translation symmetry
for w in words:
    ball=[]
    for d in range(R+1):
        for pos in itertools.combinations(range(n),d):
            for deltas in itertools.product(range(1,q),repeat=d):
                v=list(w)
                for p,dl in zip(pos,deltas): v[p]=(v[p]+dl)%q
                ball.append(idx[tuple(v)])
    m.Add(sum(x[i] for i in ball)>=1)
m.Add(sum(x)<=M)
if hintfile:
    hint=set()
    for line in open(hintfile):
        line=line.strip()
        if line and all(c.isdigit() for c in line) and len(line)==n:
            hint.add(tuple(int(c) for c in line))
    # translate hint so first codeword is 0...0
    if hint:
        first=sorted(hint)[0]
        hint={tuple((w[i]-first[i])%q for i in range(n)) for w in hint}
        for i,w in enumerate(words):
            m.AddHint(x[i], 1 if w in hint else 0)
        print("hint words",len(hint),flush=True)
s=cp_model.CpSolver(); s.parameters.max_time_in_seconds=secs; s.parameters.num_search_workers=4
s.parameters.log_search_progress=True
st=s.Solve(m)
print("status",st,s.StatusName(st))
if st in (cp_model.OPTIMAL,cp_model.FEASIBLE):
    sol=[''.join(map(str,w)) for i,w in enumerate(words) if s.Value(x[i])]
    print("size",len(sol))
    for w in sol: print(w)
