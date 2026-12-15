import itertools, sys

def score(n, l, r):
    best=None
    for side in ('L','R'):
        l2=dict(l); r2=dict(r); u={1:1}
        for i in range(2,n+1):
            u[i]=sum(l2[j]*r2[i-j] for j in range(1,i))
            if i>n//2 and i<n:
                if side=='L': l2[i]=u[i]; r2[i]=0
                else: l2[i]=0; r2[i]=u[i]
        if best is None or u[n]>best[0]: best=(u[n],l2,r2)
    return best

def search(n,m=9,c=3):
    half=n//2
    best=(0,None)
    # DFS over r_i i=2..min(m,half), r_1=1,l_1=0? L1={0},R1={1}: l1=1? sizes: l1=1,r1=1? u1=1 but l1+r1=2? Notes: L1={0},R1={1}; u_i=sum l_j r_{i-j}; l_i+r_i=u_i for i>=2. l1=r1=1.
    def dfs(i,l,r):
        nonlocal best
        if i>min(m,half):
            # fill rest of half with all-L
            l2=dict(l); r2=dict(r)
            for k in range(i,half+1):
                u=sum(l2[j]*r2[k-j] for j in range(1,k))
                l2[k]=u; r2[k]=0
            val,fl,fr=score(n,l2,r2)
            if val>best[0]: best=(val,(fl,fr))
            return
        u=sum(l[j]*r[i-j] for j in range(1,i))
        vals=set()
        for d in range(c+1):
            vals.add(d); vals.add(u-d)
        for rv in sorted(vals):
            if 0<=rv<=u:
                l[i]=u-rv; r[i]=rv; dfs(i+1,l,r)
        del l[i],r[i]
    dfs(2,{1:1},{1:1})
    return best

if __name__=='__main__':
    for n in range(9,36):
        val,(l,r)=search(n)
        print(n,val,'r=',[r[i] for i in range(1,n//2+1)])
