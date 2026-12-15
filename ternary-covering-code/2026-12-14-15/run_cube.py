import itertools,sys,time
from pysat.formula import CNF
from pysat.solvers import Cadical195
w=int(sys.argv[1])
words=list(itertools.product(range(3),repeat=7)); idx={x:i+1 for i,x in enumerate(words)}
cube_word=tuple([1]*w+[0]*(7-w))
cnf=CNF(from_file='/home/hatch/workspace/proactivity/k3-sat-2026-12-15/k3-7-3-le11.cnf')
s=Cadical195(bootstrap_with=cnf.clauses)
print('cube w',w,'assumption var',idx[cube_word],flush=True)
t0=time.time(); res=s.solve(assumptions=[idx[cube_word]])
print('result',res,'elapsed',round(time.time()-t0,1),'stats',s.accum_stats(),flush=True)
if res:
    model=[v for v in s.get_model() if 0<v<=2187]
    code=[''.join(map(str,words[v-1])) for v in model]
    print('CODE',code)
    open(f'/home/hatch/workspace/proactivity/k3-sat-2026-12-15/solution-w{w}.txt','w').write('\n'.join(code)+'\n')
