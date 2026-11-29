# Faster variant of lam01.py: the log solution Z*log t + w1 from the Frobenius method on L
# (w1 = Z*h with h = log(X^{-1}(t)/t), by Remark rem:hilbertF1), no series reversion.
# Prints Berlekamp-Massey linear complexities of the second p-adic digit of phi_1 for a/p = 0, 1, 2
# on several prefix lengths.  Usage: python3 lam01b.py p N
import sys
from fractions import Fraction as Fr
p=int(sys.argv[1]); N=int(sys.argv[2])
g=[1,2,-23,-76,-64]
hh=[0,-2,31,196,252]           # h = -t(1+2t)(2-35t-126t^2)
assert hh==[-c for c in [0,2,-31,-196,-252]]
# Frobenius method: a_m(eps) with L(sum a_m t^{m+eps}) = eps^3 t^eps ; keep a_m(0), a_m'(0)
def cfun(k,n):  # coefficient multiplying a_n in t^{n+k}, as function of exponent n (may be n+eps)
    gk=g[k]; hk=hh[k]
    return gk*n**3+Fr(3,2)*k*gk*n**2+(Fr(1,2)*k*k*gk-hk)*n-Fr(1,2)*k*hk
def dcfun(k,n):
    gk=g[k]; hk=hh[k]
    return 3*gk*n**2+3*k*gk*n+(Fr(1,2)*k*k*gk-hk)
A0=[Fr(1)]+[Fr(0)]*(N-1); A1=[Fr(0)]*N
for m in range(1,N):
    s0=Fr(0); s1=Fr(0)
    for k in range(1,5):
        if m-k<0: break
        n=m-k
        s0+=A0[n]*cfun(k,n); s1+=A1[n]*cfun(k,n)+A0[n]*dcfun(k,n)
    # (m+eps)^3 a_m(eps) = -s(eps):  a_m = -s0/m^3 ; a_m' = -(s1 - 3 m^2 a_m ... )
    A0[m]=-s0/m**3
    A1[m]=(-s1-3*m*m*A0[m])/m**3
assert all(x.denominator==1 for x in A0)
e=0
while p**(e+1)<=N: e+=1
vmax=max((-(x.numerator and 0) for x in A1),default=0)
def vp(fr):
    if fr==0: return 99
    v=0; a,b=fr.numerator,fr.denominator
    while a%p==0: a//=p; v+=1
    while b%p==0: b//=p; v-=1
    return v
S=-min(vp(x) for x in A1 if x)   # scale for w1
M=2+6*S+4; P=p**M
def red(fr,sc): return (fr.numerator*p**sc*pow(fr.denominator//p**0,1,1) if False else None)
def tomod(fr,sc):
    a,b=fr.numerator,fr.denominator; v=0
    while b%p==0: b//=p; v+=1
    assert sc>=v
    return (a*p**(sc-v)*pow(b,-1,P))%P
def mul(a,b,n=N):
    r=[0]*n
    for i,x in enumerate(a[:n]):
        if x:
            for j in range(n-i): r[i+j]+=x*b[j]
    return [v%P for v in r]
def inv(a,n=N):
    i0=pow(a[0],-1,P); r=[0]*n; r[0]=i0
    for k in range(1,n): r[k]=(-i0*sum(a[i]*r[k-i] for i in range(1,k+1)))%P
    return r
def th(a): return [(k*a[k])%P for k in range(len(a))]
def sig(a):
    r=[0]*N
    for k in range(0,(N-1)//p+1): r[k*p]=a[k]
    return r
pS=p**S
Zi=[int(x)%P for x in A0]
W1=[tomod(x,S) for x in A1]             # p^S * Z h
iZ=inv(Zi)
W2=mul(mul(W1,W1),iZ)                    # p^{2S} * Z h^2
w0=[(x*pS*pS)%P for x in Zi]; w1=[(x*pS)%P for x in W1]; w2=W2
r0=[w0,w1,w2]
r1=[th(w0),[(a+b)%P for a,b in zip(th(w1),w0)],[(a+2*b)%P for a,b in zip(th(w2),w1)]]
r2=[th(r1[0]),[(a+b)%P for a,b in zip(th(r1[1]),r1[0])],[(a+2*b)%P for a,b in zip(th(r1[2]),r1[1])]]
W=[[sig(x) for x in r] for r in (r0,r1,r2)]
def sub(a,b): return [(x-y)%P for x,y in zip(a,b)]
def C(i,j):
    rr=[k for k in range(3) if k!=i]; cc=[k for k in range(3) if k!=j]
    m=sub(mul(W[rr[0]][cc[0]],W[rr[1]][cc[1]]),mul(W[rr[0]][cc[1]],W[rr[1]][cc[0]]))
    return m if (i+j)%2==0 else [(-x)%P for x in m]
Cof=[[C(i,j) for j in range(3)] for i in range(3)]
det=[0]*N
for j in range(3): det=[(a+b)%P for a,b in zip(det,mul(W[0][j],Cof[0][j]))]
assert all(x%pS**6==0 for x in det); det=[(x//pS**6)%P for x in det]
assert det[0]%p
idet=inv(det)
def BM(s):
    Cc=[1];B=[1];L=0;m=1;b=1
    for n in range(len(s)):
        d=s[n]
        for i in range(1,L+1): d=(d+Cc[i]*s[n-i])%p
        if d==0: m+=1; continue
        T=Cc[:]; coef=d*pow(b,-1,p)%p
        Cc=Cc+[0]*(len(B)+m-len(Cc))
        for i in range(len(B)): Cc[i+m]=(Cc[i+m]-coef*B[i])%p
        if 2*L<=n: L=n+1-L;B=T;b=d;m=1
        else: m+=1
    return L
Lp=N-p-5
for k in (0,1,2):
    Aa=k*p
    ZH=[(x*pS)%P for x in W1]
    v0=[(x*pS*pS)%P for x in Zi]
    v1=[(Aa*x*pS*pS+p*y)%P for x,y in zip(Zi,ZH)]
    v2=[(Aa*Aa*x*pS*pS+2*Aa*p*y+p*p*z)%P for x,y,z in zip(Zi,ZH,W2)]
    j=1
    s=[(a1+b1+c1)%P for a1,b1,c1 in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
    phi=mul(s,idet)
    assert all(x%pS**6==0 for x in phi[:Lp])
    phi=[(x//pS**6)%(p*p) for x in phi[:Lp]]
    assert all(x%p==0 for x in phi), "phi_1 not 0 mod p"
    d1=[x//p for x in phi]
    print(f"p={p} a/p={k} phi_1/p mod p: LC on prefixes",[(n,BM(d1[:n])) for n in (Lp//4,Lp//2,Lp)],flush=True)
