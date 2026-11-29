from math import comb
from fractions import Fraction as Fr
import sys
def Sx(n,x): return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*x**(i+j) for i in range(n+1) for j in range(n+1))
def coeffs(x,g,N):
    s=[Sx(n,x) for n in range(N)]; c=[]
    for n in range(N):
        c.append((s[n]-sum(comb(n+k,2*k)*comb(2*k,k)*g**(n-k)*c[k] for k in range(n)))/comb(2*n,n))
    return c
def nullspace(M):
    M=[r[:] for r in M]; rows=len(M); cols=len(M[0]); piv=[]; r=0
    for c in range(cols):
        p=next((i for i in range(r,rows) if M[i][c]!=0),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=M[r][c]; M[r]=[x/iv for x in M[r]]
        for i in range(rows):
            if i!=r and M[i][c]!=0:
                f=M[i][c]; M[i]=[x-f*y for x,y in zip(M[i],M[r])]
        piv.append(c); r+=1
    free=[c for c in range(cols) if c not in piv]
    return free
def rec(c,N):
    for r in (1,2,3):
        for d in (1,2,3,4):
            rows=[[Fr(n**e)*c[n-i] for i in range(r+1) for e in range(d+1)] for n in range(r,N)]
            if len(rows)>(r+1)*(d+1)+4 and nullspace(rows): return (r,d)
    return None
pts=[Fr(1,9),Fr(1,16),Fr(-1,3),Fr(1,5),Fr(1,4),Fr(1),Fr(-1)]
N=26
for t in pts:
    x=t/(1+2*t)
    for g in (-1/t, 1/t, 1-x, Fr(1), -Fr(1)):
        c=coeffs(x,Fr(g),N)
        print(f"t={t} x={x} gamma={g}: c_k={[str(v) for v in c[:6]]} recurrence={rec(c,N)}",flush=True)
