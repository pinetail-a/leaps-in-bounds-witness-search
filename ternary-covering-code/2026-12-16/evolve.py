import random,subprocess,sys,time,math
n,R,M=sys.argv[1],sys.argv[2],sys.argv[3]; budget=float(sys.argv[4])
rng=random.Random(999)
def rand_params():
    return [10**rng.uniform(-1,1),10**rng.uniform(-3,0),rng.choice([0,10,50,100,500,2000]),rng.choice([0,0.001,0.01,0.05,0.2]),rng.uniform(0.05,2),rng.uniform(0,0.5)]
def mutate(p):
    q=list(p)
    for i in [0,1,3,4]:
        if rng.random()<0.5: q[i]*=10**rng.uniform(-0.5,0.5)
    if rng.random()<0.5: q[2]=max(0,int(q[2]*rng.uniform(0.3,3)))
    if rng.random()<0.5: q[5]=min(0.9,max(0,q[5]+rng.uniform(-0.2,0.2)))
    return q
def run(p,seed,secs=20):
    cmd=['./param_sa',n,R,M,str(secs),str(seed)]+[str(x) for x in p]
    out=subprocess.run(cmd,capture_output=True,text=True,cwd='/home/hatch/workspace/research/ternary').stdout
    best=None
    for line in out.splitlines():
        if line.startswith('RESULT'):
            best=int(line.split('best=')[1].split()[0])
    if best==0:
        open(f'/home/hatch/workspace/research/ternary/win-{n}-{R}-{M}.txt','w').write(out)
        print('WIN',p,flush=True)
    return best
t0=time.time(); pop=[]; gen=0
while time.time()-t0<budget:
    gen+=1
    cands=[rand_params() for _ in range(4)]+[mutate(p) for p,_ in pop[:4]]
    results=[]
    for p in cands:
        if time.time()-t0>=budget: break
        b=run(p,rng.randrange(10**6))
        print(f'gen {gen} best={b} params={p}',flush=True)
        results.append((p,b))
        if b==0: sys.exit(0)
    pop=sorted(results,key=lambda x:x[1])[:4]
    print('gen',gen,'elite',pop[0][1],pop[0][0],flush=True)
print('DONE elite',pop[0] if pop else None)
