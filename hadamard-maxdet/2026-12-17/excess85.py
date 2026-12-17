import random,math,time,sys
p=83
qr=set(pow(i,2,p) for i in range(1,p))
# Paley Hadamard order 84: Q_ij = chi(j-i), H=[[1, j^T],[-j, Q+I]]? standard
def chi(a):
    a%=p
    return 0 if a==0 else (1 if a in qr else -1)
m=84
H=[[0]*m for _ in range(m)]
H[0][0]=1
for j in range(p): H[0][1+j]=1; H[1+j][0]=-1
for i in range(p):
    for j in range(p):
        H[1+i][1+j]=chi(j-i)+(1 if i==j else 0)
# verify Hadamard
for i in range(m):
    for k in range(m):
        s=sum(H[i][j]*H[k][j] for j in range(m))
        assert s==(m if i==k else 0),(i,k,s)
print('Hadamard ok, excess',sum(map(sum,H)))
rng=random.Random(1)
secs=float(sys.argv[1]) if len(sys.argv)>1 else 30
# signing: row signs r, col signs c; excess = sum_ij r_i H_ij c_j ; also border x,y free:
# objective S = x^T (D_r H D_c)^T y ... simplify: absorb x into r? x_i r_i free sign per row; y_j c_j free per col.
# So max over sign vectors u,v of u^T H v. SA flip u_i or v_j.
u=[1]*m; v=[1]*m
Hv=[sum(H[i][j]*v[j] for j in range(m)) for i in range(m)]
uH=[sum(u[i]*H[i][j] for i in range(m)) for j in range(m)]
S=sum(u[i]*Hv[i] for i in range(m)); best=S; bu,bv=u[:],v[:]
t0=time.time(); it=0
while time.time()-t0<secs:
    it+=1; frac=(time.time()-t0)/secs; T=30*(0.5/30)**frac
    if rng.random()<0.5:
        i=rng.randrange(m); d=-2*u[i]*Hv[i]
        if d>=0 or rng.random()<math.exp(d/T):
            for j in range(m): uH[j]-=2*u[i]*H[i][j]
            u[i]*=-1; S+=d
    else:
        j=rng.randrange(m); d=-2*v[j]*uH[j]
        if d>=0 or rng.random()<math.exp(d/T):
            for i in range(m): Hv[i]-=2*v[j]*H[i][j]
            v[j]*=-1; S+=d
    if S>best: best=S; bu,bv=u[:],v[:]; print(it,'S',best,flush=True)
print('done iters',it,'best S',best,'log10det bordered',42*math.log10(84)+math.log10(1+best/84))
print('u',''.join('+' if x>0 else '-' for x in bu)); print('v',''.join('+' if x>0 else '-' for x in bv))
