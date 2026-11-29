# exact order-4 operator L = sum_{i=0}^{D} z^i P_i(theta), deg P_i <= 4, annihilating F(x0,z)
from math import comb
from fractions import Fraction as Fr
import sys
from util import ratrec
def Sx(n,x): return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*x**(i+j) for i in range(n+1) for j in range(n+1))
xn,xd=int(sys.argv[1]),int(sys.argv[2]); x0=Fr(xn,xd)
N=90; D=8; O=4
a=[Sx(n,x0) for n in range(N)]
# integer sequence b_n = a_n * xd^(2n)  (z -> z/xd^2)
b=[int(a[n]*xd**(2*n)) for n in range(N)]
cols=[(i,e) for i in range(D+1) for e in range(O+1)]
def nullvec_mod(P):
    rows=[[ (pow(n-i,e,P)*b[n-i])%P if n-i>=0 else 0 for (i,e) in cols] for n in range(N)]
    M=rows; m=len(cols); piv=[]; r=0
    for c in range(m):
        p=next((k for k in range(r,len(M)) if M[k][c]%P),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=pow(M[r][c],-1,P); M[r]=[v*iv%P for v in M[r]]
        for k in range(len(M)):
            if k!=r and M[k][c]%P:
                f=M[k][c]; M[k]=[(u-f*w)%P for u,w in zip(M[k],M[r])]
        piv.append(c); r+=1
    free=[c for c in range(m) if c not in piv]
    assert len(free)==1, len(free)
    fc=free[0]; v=[0]*m; v[fc]=1
    for row,c in enumerate(piv): v[c]=(-M[row][fc])%P
    # normalize: coefficient of (0,4) = 1
    k=cols.index((0,O)); iv=pow(v[k],-1,P); return [x*iv%P for x in v]
Ps=[(1<<61)-1,(1<<61)-1-2*0+0]  # placeholder
import random
primes=[]
q=(1<<62)
def isprime(n):
    if n<2: return False
    for d in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%d==0: return n==d
    dd=n-1;s=0
    while dd%2==0: dd//=2;s+=1
    for a_ in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a_,dd,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
while len(primes)<4:
    q-=1
    if isprime(q): primes.append(q)
vecs=[nullvec_mod(P) for P in primes]
M=1;R=[0]*len(cols)
for P,v in zip(primes,vecs):
    for j in range(len(cols)):
        t=((v[j]-R[j])*pow(M,-1,P))%P; R[j]+=M*t
    M*=P
coef={}
for j,(i,e) in enumerate(cols):
    n_,d_=ratrec(R[j],M); coef[(i,e)]=Fr(n_,d_)
# verify exactly on all N terms
ok=all(sum(coef[(i,e)]*(n-i)**e*b[n-i] for (i,e) in cols if n-i>=0)==0 for n in range(N))
print("exact verification on",N,"terms:",ok)
import pickle; pickle.dump((xn,xd,coef),open(f'pf_{xn}_{xd}.pkl','wb'))
# leading polynomial in z (coefficient of theta^4) after z-> z*xd^2 scaling back: z_true = Z/xd^2, Z variable here
lead=[coef[(i,O)] for i in range(D+1)]
print("theta^4 coefficient polynomial in Z (Z = xd^2 z):",[str(c) for c in lead])
print("P_0(theta) =",[str(coef[(0,e)]) for e in range(O+1)])
print("P_D(theta) =",[str(coef[(D,e)]) for e in range(O+1)])
