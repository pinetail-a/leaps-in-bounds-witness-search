import csv,re,glob,os,sys,json
from collections import defaultdict,Counter
sys.path.insert(0,os.path.dirname(__file__))
from s6 import read_s6
repo=os.path.expanduser('~/workspace/research/leaps-in-bounds')
lb=defaultdict(int)
for row in csv.DictReader(open(f'{repo}/literature/bounds/degree-diameter.csv')):
    m=re.match(r'degree-diameter-(\d+)-(\d+)',row['constant'])
    if m and row['lower_bound']:
        lb[int(m.group(1)),int(m.group(2))]=max(lb[int(m.group(1)),int(m.group(2))],int(row['lower_bound']))
graphs=[]
for f in glob.glob(f'{repo}/certificates/degree-diameter/*.s6')+glob.glob(f'{repo}/certificates/degree-diameter/*.s6.xz'):
    m=re.search(r'degree-diameter-(\d+)-(\d+)-lower-(\d+)\.s6',f)
    if not m: continue
    d,k,n=map(int,m.groups()); lb[d,k]=max(lb[d,k],n); graphs.append((d,k,n,f))
rows=[]
for d,k,n,f in sorted(graphs):
    if n>250000: continue
    nn,edges=read_s6(f)
    if nn!=n: continue
    deg=[0]*n
    for a,b in edges: deg[a]+=1; deg[b]+=1
    if max(deg)>d: continue
    for D in (d,d+1,d+2):
        if D>20: continue
        slack=[D-deg[v] for v in range(n)]
        # refined bound: sum deg(v)c_v<=sum slack, c_v<=ub_v; greedy fractional knap by deg
        adj_deg=deg
        ub=[0]*n
        # ub needs neighbor slack: approximate with global min slack of ... skip, use slack[v] cap? c_v<=min neighbor slack <= D-min neighbor deg; use D as cap
        # bound1: sum slack / min_deg_positive
        bound=sum(slack)/max(1,min(deg))
        need=lb[D,k]-n+1
        if need<=0: need=1
        if bound>=need and not (D==d and n==lb[d,k] and bound<5):
            rows.append({'D':D,'k':k,'src_d':d,'n':n,'curLB':lb[D,k],'need':need,'bound':round(bound,1),'file':f,'maxdeg':max(deg)})
rows.sort(key=lambda r:-(r['bound']-r['need']))
for r in rows: print(r)
json.dump(rows,open(os.path.expanduser('~/workspace/research/degree-diameter/candidates.json'),'w'),indent=1)
print(len(rows),'candidates')
