import sys
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); M=p*p
Hh=[Fr(0)]
for k in range(1,2*p): Hh.append(Hh[-1]+Fr(1,k))
def md(q): q=Fr(q); return q.numerator*pow(q.denominator,-1,M)%M
c=lambda n,i,j: comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
from collections import defaultdict
LHS=defaultdict(int)  # key (s,n)
for n in range(p*p):
    for i in range(n+1):
        for j in range(n+1):
            v=c(n,i,j)%M
            if v: LHS[(i+j,n)]=(LHS[(i+j,n)]+v)%M
# bottom sums
Fp=defaultdict(int);A=defaultdict(int);B=defaultdict(int)
for n in range(p):
    for i in range(n+1):
        for j in range(n+1):
            v=c(n,i,j); s=i+j
            Fp[(s,n)]+=v
            A[(s,n)]+=md(v*(4*Hh[n]-2*Hh[n-i]-2*Hh[n-j]))
            B[(s,n)]+=md(v*(2*Hh[s]-3*Hh[i]-3*Hh[j]+2*Hh[n-i]+2*Hh[n-j])/2)
# top series
T=defaultdict(int)
for n in range(p):
    for i in range(n+1):
        for j in range(n+1): T[(i+j,n)]+=c(n,i,j)
RHS=defaultdict(int)
for (s0,n0),f in Fp.items():
    for (s1,n1),t in T.items():
        k=(s0+p*s1,n0+p*n1)
        RHS[k]=(RHS[k]+f*t + p*(A[(s0,n0)]*n1*t + B[(s0,n0)]*s1*t))%M
keys=set(LHS)|set(RHS)
bad=[k for k in keys if (LHS[k]-RHS[k])%M]
print(p,"mismatches",len(bad),"of",len(keys), sorted(bad)[:8])
