import sys
from fractions import Fraction as Fr
from math import comb
from collections import defaultdict
p=int(sys.argv[1]); M=p*p
# bivariate series in (e,d) truncated total degree 2: dict {(a,b):coef}
DEG=2
def mul(A,B):
    R=defaultdict(Fr)
    for (a,b),u in A.items():
        for (c,d),v in B.items():
            if a+b+c+d<=DEG: R[(a+c,b+d)]+=u*v
    return R
def inv(A):
    a0=A[(0,0)]; X={k:v/a0 for k,v in A.items() if k!=(0,0)}
    R={(0,0):Fr(1)}; term={(0,0):Fr(1)}
    for k in range(1,DEG+1):
        term=mul(term,{kk:-v for kk,v in X.items()}); 
        for kk,v in term.items(): R[kk]=R.get(kk,0)+v
    return {k:v/a0 for k,v in R.items()}
def lin(c0,ce,cd): return {(0,0):Fr(c0),(1,0):Fr(ce),(0,1):Fr(cd)}
def P(m,ue,ud):  # Gamma(1+u+m)/Gamma(1+u), u = ue*e+ud*d
    R={(0,0):Fr(1)}
    if m>=0:
        for k in range(1,m+1): R=mul(R,lin(k,ue,ud))
        return R
    D={(0,0):Fr(1)}
    for k in range(0,-m): D=mul(D,lin(-k,ue,ud))
    return inv_poly(D)
def inv_poly(D):
    # D may have zero constant term -> P_m infinite; caller avoids by using 1/P directly
    raise Exception
def invP(m,ue,ud):  # 1/P_m
    if m<0:
        R={(0,0):Fr(1)}
        for k in range(0,-m): R=mul(R,lin(-k,ue,ud))
        return R
    return inv(P(m,ue,ud))
def cdef(n,i,j,sc):
    e,d=sc,sc
    Bi=mul(P(n,e,0),mul(invP(i,0,d),invP(n-i,e,-d)))
    Bj=mul(P(n,e,0),mul(invP(j,0,d),invP(n-j,e,-d)))
    Bs=mul(P(i+j,0,2*d),mul(invP(i,0,d),invP(j,0,d)))
    return mul(mul(mul(Bi,Bi),mul(Bj,Bj)),Bs)
Hh=[Fr(0)]
for k in range(1,2*p): Hh.append(Hh[-1]+Fr(1,k))
mons=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]
L=defaultdict(lambda: defaultdict(Fr))
NMAX=p*p-1
for n in range(NMAX):
    for i in range(n+3):
        for j in range(n+3):
            v=cdef(n,i,j,p)
            for k,c in v.items(): L[(i+j,n)][k]+=c
R=defaultdict(lambda: defaultdict(Fr))
top={}
for n1 in range(p):
    for i1 in range(n1+3):
        for j1 in range(n1+3):
            top[(n1,i1,j1)]=cdef(n1,i1,j1,1)
for n0 in range(p):
    for i0 in range(n0+1):
        for j0 in range(n0+1):
            c0=comb(n0,i0)**2*comb(n0,j0)**2*comb(i0+j0,i0)
            al=4*Hh[n0]-2*Hh[n0-i0]-2*Hh[n0-j0]; be=(2*Hh[i0+j0]-3*Hh[i0]-3*Hh[j0]+2*Hh[n0-i0]+2*Hh[n0-j0])/2
            for (n1,i1,j1),t in top.items():
                key=(i0+j0+p*(i1+j1),n0+p*n1)
                if key[1]>=NMAX: continue
                fac={(0,0):1+p*(n1*al+(i1+j1)*be),(1,0):p*al,(0,1):2*p*be}
                for k,c in mul(t,fac).items(): R[key][k]+=c0*c
def vp(q):
    if q==0: return 99
    n,d=q.numerator,q.denominator;k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
keys=sorted(set(L)|set(R))
diff={k:{m:L[k][m]-R[k][m] for m in mons} for k in keys}
for m in mons: print(p,m,"min v(L-R)",min(vp(diff[k][m]) for k in keys),"min v(L)",min(vp(L[k][m]) for k in keys))
import pickle; pickle.dump((keys,diff),open(f'def2_{p}.pkl','wb'))
