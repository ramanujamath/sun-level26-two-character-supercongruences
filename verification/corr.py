import numpy as np, sys
from count2 import count
from trunc import primes, jac
from fractions import Fraction as Fr
def sqf(n):
    n=int(n); s=1 if n>0 else -1; n=abs(n); r=1; d=2
    while d*d<=n:
        while n%(d*d)==0: n//=d*d
        if n%d==0: r*=d; n//=d
        d+=1
    return s*r*n
xn,xd,zn,zd=map(int,sys.argv[1:5])
ps=[p for p in primes(330) if p>13 and xd%p and zd%p and xn%p and zn%p]
E=[]
for p in ps:
    x=xn*pow(xd,-1,p)%p; z=zn*pow(zd,-1,p)%p
    E.append((count(p,x,z)-(p*p-6*p+18))/p)
E=np.array(E)
cands=sorted({sqf(d) for d in range(-400,401) if d})
sc=[]
for D in cands:
    ch=np.array([jac(D%p,p) for p in ps]); 
    if (ch==0).any(): continue
    sc.append((float(np.mean(E*ch)),D))
sc.sort(reverse=True); print("x=%d/%d z=%d/%d"%(xn,xd,zn,zd),"top:",[(round(a,2),D) for a,D in sc[:6]])
