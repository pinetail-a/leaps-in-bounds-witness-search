import random,math,time,sys,itertools
p=83; qr=set(pow(i,2,p) for i in range(1,p))
def chi(a):
 a%=p; return 0 if a==0 else (1 if a in qr else -1)
m=84; H=[[0]*m for _ in range(m)]; H[0][0]=1
for j in range(p): H[0][1+j]=1; H[1+j][0]=-1
for i in range(p):
 for j in range(p): H[1+i][1+j]=chi(j-i)+(1 if i==j else 0)
rng=random.Random(7); secs=float(sys.argv[1])
best=-10**9; bestcfg=None; t0=time.time(); trials=0
while time.time()-t0<secs:
 trials+=1
 triple=rng.sample(range(m),3)
 # c_j = r_a H_aj r_b H_bj r_c H_cj with r for triple rows =1 wlog? row sign flips of triple rows flip all c
 c=[H[triple[0]][j]*H[triple[1]][j]*H[triple[2]][j] for j in range(m)]
 # row sums with col signs c; each row sign free except triple rows? flipping triple row sign flips c all -> excess sign flip for others... fix triple r=1, others choose sign = sign(rowsum)
 nu=0
 for i in range(m):
  s=sum(H[i][j]*c[j] for j in range(m))
  nu+= s if i in triple else abs(s)
 if nu>best: best=nu; bestcfg=(triple,c); print(trials,'nu',best,'mu',(168+best)/4,flush=True)
print('done trials',trials,'best nu',best,'need >=692')
