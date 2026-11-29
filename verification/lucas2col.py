import sys
from fractions import Fraction as Fr
from math import comb
from collections import defaultdict
p=int(sys.argv[1]); M=p*p
Hh=[Fr(0)]
for k in range(1,3*p*p): Hh.append(Hh[-1]+Fr(1,k))
def md(q): q=Fr(q); assert q.denominator%p, q; return q.numerator*pow(q.denominator,-1,M)%M
c=lambda n,i,j: comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
al=lambda n,i,j: 4*Hh[n]-2*Hh[n-i]-2*Hh[n-j]
ga=lambda n,i,j: 2*Hh[i+j]-3*Hh[i]-3*Hh[j]+2*Hh[n-i]+2*Hh[n-j]
def series(nmax,w):
    S=defaultdict(Fr)
    for n in range(nmax):
        for i in range(n+1):
            for j in range(n+1):
                S[(i+j,n)]+=c(n,i,j)*w(n,i,j)
    return S
one=lambda n,i,j:1
Fb=series(p,one); Ab=series(p,lambda n,i,j: al(n,i,j)); Bb=series(p,lambda n,i,j: ga(n,i,j)/2)
Ft=series(p,one); At=series(p,al); Gt=series(p,ga)   # top series (n1<p)
def check(name,LHSfull,top,extra):
    # RHS = sum_{bottom} Fb*top^sigma + p[Ab*theta_z top + Bb*theta_x top] + p*extra_bottom*Ft^sigma
    R=defaultdict(int)
    for (s0,n0),f in Fb.items():
        for (s1,n1),t in top.items():
            k=(s0+p*s1,n0+p*n1); R[k]=(R[k]+md(f*t)+p*md(Ab[(s0,n0)]*n1*t+Bb[(s0,n0)]*s1*t))%M
    for (s0,n0),e in extra.items():
        for (s1,n1),t in Ft.items():
            k=(s0+p*s1,n0+p*n1); R[k]=(R[k]+p*md(e*t))%M
    L={k:md(p*v) for k,v in LHSfull.items()}
    keys=set(L)|set(R); bad=[k for k in keys if (L.get(k,0)-R.get(k,0))%M]
    print(p,name,"mismatches",len(bad),"/",len(keys),sorted(bad)[:5])
Afull=series(p*p,al); Gfull=series(p*p,ga)
check("G1 column (eps)",Afull,At,Ab)
check("H column (delta)",Gfull,Gt,{k:2*v for k,v in Bb.items()})
