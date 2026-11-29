import sys
from fractions import Fraction as Fr
from math import comb, factorial
from collections import defaultdict
p=int(sys.argv[1]); E=int(sys.argv[2]) if len(sys.argv)>2 else 3; M=p*p
def pmul(a,b): return [sum(a[k]*b[d-k] for k in range(d+1)) for d in range(E)]
def binom_eps(n,i,sc):  # C(n+sc*eps, i) as eps-series
    r=[Fr(1)]+[Fr(0)]*(E-1)
    for k in range(i): r=pmul(r,[Fr(n-k),Fr(sc)]+[Fr(0)]*(E-2))
    return [x/factorial(i) for x in r]
def cdef(n,i,j,sc):
    a=binom_eps(n,i,sc); b=binom_eps(n,j,sc)
    return [x*comb(i+j,i) for x in pmul(pmul(a,a),pmul(b,b))]
def md(q): assert q.denominator%p,q; return q.numerator*pow(q.denominator,-1,M)%M
Hh=[Fr(0)]
for k in range(1,2*p): Hh.append(Hh[-1]+Fr(1,k))
L=defaultdict(lambda:[Fr(0)]*E)
for n in range(p*p-1):
    for i in range(n+2):        # i up to n+1 matters? C(n+eps,i) for i>n is O(eps); include i<=n+E
        for j in range(n+2):
            if i>n+E-1 or j>n+E-1: continue
            v=cdef(n,i,j,p)
            if any(v):
                key=(i+j,n)
                L[key]=[a+b for a,b in zip(L[key],v)]
R=defaultdict(lambda:[Fr(0)]*E)
top={}
for n1 in range(p):
    for i1 in range(n1+E):
        for j1 in range(n1+E):
            v=cdef(n1,i1,j1,1)
            if any(v): top[(n1,i1,j1)]=v
for n0 in range(p):
    for i0 in range(n0+1):
        for j0 in range(n0+1):
            c0=comb(n0,i0)**2*comb(n0,j0)**2*comb(i0+j0,i0)
            al=4*Hh[n0]-2*Hh[n0-i0]-2*Hh[n0-j0]; be=(2*Hh[i0+j0]-3*Hh[i0]-3*Hh[j0]+2*Hh[n0-i0]+2*Hh[n0-j0])/2
            for (n1,i1,j1),t in top.items():
                s1=i1+j1
                fac=[1+p*(n1*al+s1*be),p*al]+[Fr(0)]*(E-2)
                v=pmul([c0*x for x in t],fac)
                key=(i0+j0+p*s1,n0+p*n1)
                R[key]=[a+b for a,b in zip(R[key],v)]
def vp(q):
    if q==0: return 99
    n,d=q.numerator,q.denominator;k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
keys=[k for k in set(L)|set(R) if k[1]<p*p-1]
for e in range(E):
    vals=[vp(L[k][e]-R[k][e]) for k in keys]
    print(p,"eps^%d"%e,"min v_p(L-R) =",min(vals),"  min v_p(L) =",min(vp(L[k][e]) for k in keys))
