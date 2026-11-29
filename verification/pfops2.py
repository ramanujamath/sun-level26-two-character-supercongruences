from fractions import Fraction as Fr
from math import comb
import sys
M0=22
Fc={}
for n in range(M0+1):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j; Fc[(s,n)]=Fc.get((s,n),0)+comb(n,i)**2*comb(n,j)**2*comb(s,i)
def kernel(K,L,extra_rows=None):
    ab=[(a,b) for a in range(3) for b in range(3) if a+b<=2]
    unk=[(a,b,k,l) for (a,b) in ab for k in range(K+1) for l in range(L+1)]
    rows=[]
    for M in range(M0+1):
        for N in range(2*M+1):
            r=[Fr(0)]*len(unk)
            for t,(a,b,k,l) in enumerate(unk):
                v=Fc.get((N-k,M-l))
                if v: r[t]=Fr(v*(M-l)**a*(N-k)**b)
            if any(r): rows.append(r)
    # rref
    m=len(rows); n=len(unk); piv=[]; r=0
    A=rows
    for c in range(n):
        k=next((i for i in range(r,m) if A[i][c]!=0),None)
        if k is None: continue
        A[r],A[k]=A[k],A[r]; inv=1/A[r][c]; A[r]=[x*inv for x in A[r]]
        for i in range(m):
            if i!=r and A[i][c]!=0:
                f=A[i][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
        piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv]
    ker=[]
    for f in free:
        v=[Fr(0)]*n; v[f]=Fr(1)
        for i,c in enumerate(piv): v[c]=-A[i][f]
        ker.append(v)
    return unk,ker
def show(unk,v):
    from collections import defaultdict
    d=defaultdict(dict)
    for (a,b,k,l),c in zip(unk,v):
        if c: d[(a,b)][(k,l)]=c
    out=[]
    for (a,b),poly in sorted(d.items()):
        ps=" + ".join(f"{c}*x^{k}z^{l}" for (k,l),c in sorted(poly.items()))
        out.append(f"[th_z^{a} th_x^{b}]: {ps}")
    return "\n".join(out)
unk,ker=kernel(2,1)
print("P1:"); print(show(unk,ker[0]))
unk2,ker2=kernel(2,2)
print("dim",len(ker2))
for v in ker2: print("--"); print(show(unk2,v))
import pickle; pickle.dump((unk,ker,unk2,ker2),open('pfexact.pkl','wb'))
