import itertools, sys
n,R,M=7,3,11
words=list(itertools.product(range(3),repeat=n))
idx={w:i+1 for i,w in enumerate(words)}  # DIMACS var id
def ball(w):
    out=[]
    for d in range(R+1):
        for pos in itertools.combinations(range(n),d):
            for deltas in itertools.product([1,2],repeat=d):
                v=list(w)
                for p,dl in zip(pos,deltas): v[p]=(v[p]+dl)%3
                out.append(idx[tuple(v)])
    return out
clauses=[]
clauses.append([idx[(0,)*n]])  # translation symmetry: 0-word in code
for w in words:
    clauses.append(ball(w))
cover_clauses=len(clauses)
# sequential counter (Sinz) for sum x_i <= M over N=2187 vars
N=len(words); K=M
next_var=N+1
s={}
for i in range(N-1):
    for j in range(K):
        s[(i,j)]=next_var; next_var+=1
# x0 -> s0,0 ; -s0,j>0
clauses.append([-1, s[(0,0)]])
for j in range(1,K): clauses.append([-s[(0,j)]])
for i in range(1,N-1):
    xi=i+1
    clauses.append([-xi, s[(i,0)]])
    clauses.append([-s[(i-1,0)], s[(i,0)]])
    for j in range(1,K):
        clauses.append([-xi, -s[(i-1,j-1)], s[(i,j)]])
        clauses.append([-s[(i-1,j)], s[(i,j)]])
    clauses.append([-xi, -s[(i-1,K-1)]])
clauses.append([-(N), -s[(N-2,K-1)]])  # last var x_N
with open(sys.argv[1],'w') as f:
    f.write(f"p cnf {next_var-1} {len(clauses)}\n")
    for c in clauses: f.write(' '.join(map(str,c))+' 0\n')
print(f"vars={next_var-1} clauses={len(clauses)} cover_clauses={cover_clauses} ball={len(ball(words[0]))}")
# verify configs
def uncovered(code):
    cov=set()
    for c in code:
        for v in ball(tuple(int(ch) for ch in c)): cov.add(v)
    return N-len(cov)
cert="0002022 0010120 0012221 0021222 1100210 1110112 1111010 1222110 2122101 2201101 2212202 2220001".split()
print("cert12 size",len(cert),"uncovered",uncovered(cert))
best=[l.strip() for l in open('/home/hatch/workspace/research/ternary/vlns-best-7-3.txt') if l.strip() and not l.startswith('#')]
print("vlns-best size",len(best),"uncovered",uncovered(best))
