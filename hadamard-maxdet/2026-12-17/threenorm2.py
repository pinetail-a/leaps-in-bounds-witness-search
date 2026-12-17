import itertools
# Paley type II q=41: conference matrix C order42, H=[[C+I, C-I],[C-I, -C-I]]? variants
q=41; qr=set(pow(i,2,q) for i in range(1,q))
def chi(a):
 a%=q; return 0 if a==0 else (1 if a in qr else -1)
# Jacobsthal Q 41x41, conference C=[[0,j^T],[j,Q]]? q=1mod4 Q symmetric
n=q+1
C=[[0]*n for _ in range(n)]
for j in range(q): C[0][1+j]=1; C[1+j][0]=1
for i in range(q):
 for j in range(q): C[1+i][1+j]=chi(j-i)
m=2*n
for variant in range(4):
 H=[[0]*m for _ in range(m)]
 for i in range(n):
  for j in range(n):
   d=1 if i==j else 0
   if variant==0: H[i][j]=C[i][j]+d; H[i][n+j]=C[i][j]-d; H[n+i][j]=C[i][j]-d; H[n+i][n+j]=-C[i][j]-d
   elif variant==1: H[i][j]=C[i][j]+d; H[i][n+j]=C[i][j]-d; H[n+i][j]=-C[i][j]+d; H[n+i][n+j]=C[i][j]+d
   elif variant==2: H[i][j]=C[i][j]-d; H[i][n+j]=C[i][j]+d; H[n+i][j]=C[i][j]+d; H[n+i][n+j]=-C[i][j]+d
   else: H[i][j]=C[i][j]+d; H[i][n+j]=-C[i][j]+d; H[n+i][j]=C[i][j]-d; H[n+i][n+j]=C[i][j]+d
 ok=all(sum(H[i][j]*H[k][j] for j in range(m))==(m if i==k else 0) for i in range(m) for k in range(m))
 print('variant',variant,'hadamard',ok)
 if ok:
  best=-10**9
  for a,b,c in itertools.combinations(range(m),3):
   cs=[H[a][j]*H[b][j]*H[c][j] for j in range(m)]
   nu=sum((sum(H[i][j]*cs[j] for j in range(m)) if i in (a,b,c) else abs(sum(H[i][j]*cs[j] for j in range(m)))) for i in range(m))
   best=max(best,nu)
  print(' best nu',best)
