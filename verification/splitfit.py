# fit the separate pieces sum S_k z^k and sum k S_k z^k mod p^2 at primes inert in Q(sqrt-78)
import sys
from math import comb
from util import ratrec
def isprime(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
X,Zd,DD,C1,C2=map(int,sys.argv[1:6])
data={}
for p in [q for q in range(13,200) if isprime(q)]:
    if X%p==0 or Zd%p==0 or DD%p==0 or leg(-DD,p)!=-1: continue
    M=p*p; xi=pow(X,-1,M); zi=pow(Zd,-1,M)
    s0=s1=0
    for k in range(p):
        S=sum(comb(k,i)**2*comb(k,j)**2*comb(i+j,i)*pow(xi,i+j,M) for i in range(k+1) for j in range(k+1))%M
        t=S*pow(zi,k,M)%M; s0=(s0+t)%M; s1=(s1+k*t)%M
    assert s0%p==0 and s1%p==0, (p,s0%p,s1%p)
    data[p]=((s0//p)%p,(s1//p)%p,leg(C1,p),leg(C2,p))
#
# CRT within character classes
from util import crtfit
for cls in ((1,1),(-1,-1),(1,-1),(-1,1)):
    ps=[p for p,v in data.items() if (v[2],v[3])==cls]
    for idx,name in ((0,'sum S'),(1,'sum kS')):
        res=[(p,data[p][idx]) for p in ps]
        r=crtfit(res) if res else None
        print(cls,name,ps,'->',r)
