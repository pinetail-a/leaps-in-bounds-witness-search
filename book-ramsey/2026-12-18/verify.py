#!/usr/bin/env python3
import sys, re
# usage: verify.py file [V m n]  -- extracts last V lines of 0/1 of length V
path=sys.argv[1]; V=int(sys.argv[2]) if len(sys.argv)>2 else 22
m=int(sys.argv[3]) if len(sys.argv)>3 else 4
n=int(sys.argv[4]) if len(sys.argv)>4 else 7
lines=[l.strip() for l in open(path) if re.fullmatch(r'[01]{%d}'%V, l.strip())]
assert len(lines)>=V, f"only {len(lines)} matrix lines"
a=lines[-V:]
assert all(a[i][i]=='0' for i in range(V)), "diagonal nonzero"
assert all(a[i][j]==a[j][i] for i in range(V) for j in range(V)), "asymmetric"
E=0; worst_e=0; worst_n=0; viol=[]
for i in range(V):
 for j in range(i+1,V):
  if a[i][j]=='1':
   c=sum(1 for k in range(V) if a[i][k]=='1' and a[j][k]=='1')
   worst_e=max(worst_e,c)
   if c>m-1: E+=c-(m-1); viol.append((i,j,'edge',c))
  else:
   c=sum(1 for k in range(V) if k!=i and k!=j and a[i][k]=='0' and a[j][k]=='0')
   worst_n=max(worst_n,c)
   if c>n-1: E+=c-(n-1); viol.append((i,j,'nonedge',c))
print(f"V={V} m={m} n={n} E={E} max_common_adj_on_edge={worst_e} (<= {m-1} needed) max_common_nonadj_on_nonedge={worst_n} (<= {n-1} needed) violations={len(viol)}")
for v in viol: print(" viol",v)
print("OK E=0" if E==0 else "NOT a witness")
