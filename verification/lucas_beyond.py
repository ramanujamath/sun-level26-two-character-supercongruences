import sys
from fractions import Fraction as Fr
from math import comb
from collections import defaultdict
p=int(sys.argv[1]); M=p*p; NMAX=int(sys.argv[2])
Hh=[Fr(0)]
for k in range(1,2*p): Hh.append(Hh[-1]+Fr(1,k))
def md(q): q=Fr(q); return q.numerator*pow(q.denominator,-1,M)%M
c=lambda n,i,j: comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
LHS=defaultdict(int)
for n in range(NMAX):
    for i in range(n+1):
        for j in range(n+1):
            v=c(n,i,j)%M
            if v: LHS[(i+j,n)]=(LHS[(i+j,n)]+v)%M
Fp=defaultdict(int);A=defaultdict(int);B=defaultdict(int)
for n in range(p):
    for i in range(n+1):
        for j in range(n+1):
            v=c(n,i,j); s=i+j
            Fp[(s,n)]+=v
            A[(s,n)]+=md(v*(4*Hh[n]-2*Hh[n-i]-2*Hh[n-j]))
            B[(s,n)]+=md(v*(2*Hh[s]-3*Hh[i]-3*Hh[j]+2*Hh[n-i]+2*Hh[n-j])/2)
T=defaultdict(int)
for n in range((NMAX+p-1)//p+1):
    for i in range(n+1):
        for j in range(n+1): T[(i+j,n)]+=c(n,i,j)
RHS=defaultdict(int)
for (s0,n0),f in Fp.items():
    for (s1,n1),t in T.items():
        k=(s0+p*s1,n0+p*n1)
        if k[1]<NMAX: RHS[k]=(RHS[k]+f*t+p*(A[(s0,n0)]*n1*t+B[(s0,n0)]*s1*t))%M
bad=defaultdict(int)
for k in set(LHS)|set(RHS):
    if (LHS[k]-RHS[k])%M: bad[k[1]//(p*p)]+=1
print("p",p,"failures by block of z-degree [m p^2,(m+1)p^2):",dict(bad))
