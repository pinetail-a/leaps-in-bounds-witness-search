import subprocess,sys,os,json
sys.path.insert(0,os.path.dirname(__file__))
from s6 import read_s6
base=os.path.expanduser('~/workspace/research/degree-diameter')
cert=os.path.expanduser('~/workspace/research/leaps-in-bounds/certificates/degree-diameter')
def run(fname,D,sec=10,seed=1):
    path=os.path.join(cert,fname)
    n,e=read_s6(path)
    ef=os.path.join(base,'tmp.edges')
    with open(ef,'w') as f:
        f.write(f"{n} {len(e)}\n")
        for a,b in e: f.write(f"{a} {b}\n")
    out=subprocess.run([os.path.join(base,'twin_sa'),ef,str(D),str(sec),str(seed)],capture_output=True,text=True)
    line=out.stdout.splitlines()[0]
    c=[int(x) for x in out.stdout.splitlines()[1].split()[1:]]
    added=sum(c)
    # verify
    adj=[[] for _ in range(n)]
    for a,b in e: adj[a].append(b); adj[b].append(a)
    ok=all(sum(c[w] for w in adj[v])<=D-len(adj[v]) for v in range(n))
    print(f"{fname} D={D} added={added} total={n+added} feasible={ok}",flush=True)
    json.dump({'file':fname,'D':D,'n':n,'added':added,'c':c},open(os.path.join(base,f"sa-{fname.replace('.s6.xz','').replace('.s6','')}-D{D}.json"),'w'))
    return added
if __name__=='__main__':
    sec=int(sys.argv[1]); specs=sys.argv[2:]
    for s in specs:
        f,D=s.rsplit(':',1); run(f,int(D),sec)
