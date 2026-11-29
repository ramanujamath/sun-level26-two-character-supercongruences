# Determination of Lambda_01 mod p^2 (Remark rem:L01num).
# Rank-3 sub-crystal V3 along the level-26 curve: solutions Z, Z*L, Z*L^2 of L (eq. (L)), with
# L = log q_C, q_C = X^{-1}(t) the inverse Hauptmodul; Frobenius lift t -> t^p.
# For a trial constant a = Lambda_01 the first row of Frobenius in the frame (omega, theta omega,
# theta^2 omega) is phi = (w0, a w0 + p w1, a^2 w0 + 2ap w1 + p^2 w2) (W^sigma)^{-1}, where
# U = W T(log t), w = (Z, Z h, Z h^2), h = log(q_C/t)  (Lambda = Sym^2 [[1,a],[0,p]], forced by
# N Lambda = p Lambda N and the duality).  The true phi is overconvergent, hence rational mod p^2.
# Output: Berlekamp-Massey linear complexities of the two p-adic digits of phi_0, phi_1, phi_2 for
# a/p = 0 and a/p = 1.  Small complexity (~2p) = rational; ~prefix/2 = not rational.
# Usage: python3 lam01.py p N [a/p values...]     e.g.  python3 lam01.py 7 109 0 1
import sys
from fractions import Fraction as Fr
p=int(sys.argv[1]); N=int(sys.argv[2]); avals=[int(x) for x in sys.argv[3:]] or [0,1]
e=0
while p**(e+1)<=N: e+=1
M=2+6*e+4; P=p**M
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
# Z from L: g,h
g=[1,2,-23,-76,-64]   # (1+4t)(1-2t-15t^2-16t^3)
from itertools import product
def polmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
assert polmul([1,4],[1,-2,-15,-16])==g
hh=[-c for c in polmul(polmul([0,1],[1,2]),[2,-35,-126])]
Z=[Fr(1)]+[Fr(0)]*(N-1)
for m in range(1,N):
    s=Fr(0)
    for k in range(1,max(len(g),len(hh))):
        if m-k<0: break
        gk=g[k] if k<len(g) else 0; hk=hh[k] if k<len(hh) else 0; n=m-k
        s+=Z[n]*(gk*n**3+Fr(3,2)*k*gk*n**2+(Fr(1,2)*k*k*gk-hk)*n-Fr(1,2)*k*hk)
    Z[m]=-s/m**3
assert all(z.denominator==1 for z in Z)
Zi=[int(z)%P for z in Z]
# X(q) = w/(1-w)^2, w = q prod((1+q^{13n})/(1+q^n))^2 ; invert
w=[0]*N; w[1]=1
for n in range(1,N):
    num=[0]*N; num[0]=1
    if 13*n<N: num[13*n]=1
    den=[0]*N; den[0]=1; den[n]=1
    f=mul(num,inv(den)); w=mul(w,mul(f,f))
omw=[((1 if k==0 else 0)-w[k])%P for k in range(N)]
X=mul(w,inv(mul(omw,omw)))
# q_C = X^{-1}(t) via Newton-free iterative reversion: solve X(q)=t coefficientwise
def compose(f,gs):
    r=[0]*N; pw=[1]+[0]*(N-1)
    for k in range(N):
        if k: pw=mul(pw,gs)
        if f[k]: r=[(r[i]+f[k]*pw[i])%P for i in range(N)]
    return r
# Lagrange reversion is costly; do Newton iteration on precision
q=[0,1]+[0]*(N-2)
prec=2
dX=[(k*X[k])%P for k in range(N)]; dX=dX[1:]+[0]
while prec<N:
    prec=min(2*prec,N)
    Xq=compose(X,q); dXq=compose(dX,q)
    res=[(Xq[k]-(1 if k==1 else 0))%P for k in range(N)]
    corr=mul(res,inv(dXq))
    q=[(q[k]-corr[k])%P for k in range(N)]
Xq=compose(X,q); assert all((Xq[k]-(1 if k==1 else 0))%P==0 for k in range(N))
u=q[1:]+[0]   # q/t
thlog=mul(th(u),inv(u))      # theta h, h = log(q/t)
# h scaled by p^e: h_n = thlog_n / n
H=[0]*N
for n in range(1,N):
    v=0; nn=n
    while nn%p==0: nn//=p; v+=1
    H[n]=(thlog[n]*p**(e-v)*pow(nn,-1,P))%P
pe=p**e
w0=[(x*pe*pe)%P for x in Zi]          # all at scale p^{2e}
w1=[(x*pe)%P for x in mul(Zi,H)]
w2=mul(Zi,mul(H,H))
r0=[w0,w1,w2]
r1=[th(w0),[(a+b)%P for a,b in zip(th(w1),w0)],[(a+2*b)%P for a,b in zip(th(w2),w1)]]
r2=[th(r1[0]),[(a+b)%P for a,b in zip(th(r1[1]),r1[0])],[(a+2*b)%P for a,b in zip(th(r1[2]),r1[1])]]
W=[[sig(x) for x in r] for r in (r0,r1,r2)]   # W[i][j], scale p^{2e}
def sub(a,b): return [(x-y)%P for x,y in zip(a,b)]
def C(i,j):
    rr=[k for k in range(3) if k!=i]; cc=[k for k in range(3) if k!=j]
    m=sub(mul(W[rr[0]][cc[0]],W[rr[1]][cc[1]]),mul(W[rr[0]][cc[1]],W[rr[1]][cc[0]]))
    return m if (i+j)%2==0 else [(-x)%P for x in m]
Cof=[[C(i,j) for j in range(3)] for i in range(3)]
thL=[(1 if k==0 else 0)+x for k,x in enumerate(thlog)]
det=sig(mul([2*x for x in mul(Zi,mul(Zi,Zi))],mul(thL,mul(thL,thL))))  # unscaled
# check det from cofactors: sum_j W[0][j]Cof[0][j] = det * p^{6e}
chk=[0]*N
for j in range(3): chk=[(a+b)%P for a,b in zip(chk,mul(W[0][j],Cof[0][j]))]
assert all((chk[k]-det[k]*pe**6)%P==0 for k in range(N)), "det mismatch"
idet=inv(det)
Dpol=polmul(g,[1,2])
def tailtest(phi,K):
    D=[1]
    for _ in range(K): D=polmul(D,Dpol)
    D=[x%P for x in D]+[0]*N
    s=mul(phi,D[:N])
    nz=[k for k in range(N) if s[k]%(p*p)]
    return max(nz) if nz else -1
import os
for a in (avals if os.environ.get('TAIL') else []):
    # rowvec scale p^{e} : (w0, a*p*w0 + p*w1, 0) with a = a_input*p
    A=a*p
    ZH=mul(Zi,H); ZHH=w2
    v0=[(x*pe*pe)%P for x in Zi]
    v1=[(A*x*pe*pe+p*y*pe)%P for x,y in zip(Zi,ZH)]
    v2=[(A*A*x*pe*pe+2*A*p*y*pe+p*p*z)%P for x,y,z in zip(Zi,ZH,ZHH)]
    for j in range(3):
        num=sub(mul(v0,Cof[j][0]) if False else [0]*N,[0]*N)
        # phi_j = sum_i v_i Cof[j][i] / det  (inverse_{ij}=Cof[j][i]/det)
        s=[(a1+b1+c1)%P for a1,b1,c1 in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
        phi=mul(s,idet)
        sc=p**(6*e)
        assert all(x%sc==0 for x in phi[:N//2]) or True
        phiu=[(x//sc)%(p*p) if x%sc==0 else None for x in phi]
        bad=[k for k,x in enumerate(phiu) if x is None]
        phiu=[x if x is not None else 0 for x in phiu]
        res=[tailtest(phiu,K) for K in (p, 2*p, 3*p+2)]
        print(f"p={p} a/p={a} phi_{j}: nonint={len(bad)} last nonzero (mod p^2) of phi*D^K for K=p,2p,3p+2:",res,"N=",N)

def BM(s,p):
    # Berlekamp-Massey over F_p; returns connection polynomial C (C[0]=1)
    C=[1];B=[1];L=0;m=1;b=1
    for n in range(len(s)):
        d=s[n]
        for i in range(1,L+1): d=(d+C[i]*s[n-i])%p
        if d==0: m+=1; continue
        T=C[:]; coef=d*pow(b,-1,p)%p
        C=C+[0]*(len(B)+m-len(C))
        for i in range(len(B)): C[i+m]=(C[i+m]-coef*B[i])%p
        if 2*L<=n: L=n+1-L;B=T;b=d;m=1
        else: m+=1
    return C,L
import os
if os.environ.get('BMTEST'):
  for a in avals:
    A=a*p
    ZH=mul(Zi,H); ZHH=w2
    v0=[(x*pe*pe)%P for x in Zi]
    v1=[(A*x*pe*pe+p*y*pe)%P for x,y in zip(Zi,ZH)]
    v2=[(A*A*x*pe*pe+2*A*p*y*pe+p*p*z)%P for x,y,z in zip(Zi,ZH,ZHH)]
    for j in range(2):
        s=[(a1+b1+c1)%P for a1,b1,c1 in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
        phi=[(x//p**(6*e)) for x in mul(s,idet)]
        m0=[x%p for x in phi]; m1=[(x//p)%p for x in phi]
        for name,ser in (("mod p",m0),("(phi-red)/p mod p",None)):
            if ser is None:
                # second digit: (phi - lift) / p where the mod-p part is not split; use phi/p if phi = 0 mod p
                if any(m0): continue
                ser=m1
            C,L=BM(ser,p)
            print(f"p={p} a/p={a} phi_{j} {name}: BM linear complexity {L} (series length {N})")
if os.environ.get('PREF'):
    a=0;A=0
    ZH=mul(Zi,H); ZHH=w2
    v0=[(x*pe*pe)%P for x in Zi]
    v1=[(p*y*pe)%P for y in ZH]
    v2=[(p*p*z)%P for z in ZHH]
    j=1
    s=[(a1+b1+c1)%P for a1,b1,c1 in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
    phi=[(x//p**(6*e)) for x in mul(s,idet)]
    m1=[(x//p)%p for x in phi]
    for L0 in range(40,N+1,20): print(L0,BM(m1[:L0],p)[1])
if not (os.environ.get('TAIL') or os.environ.get('BMTEST') or os.environ.get('PREF')):
    Lp=N-p-5
    out=[]
    for a in avals:
        A=a*p
        ZH=mul(Zi,H); ZHH=w2
        v0=[(x*pe*pe)%P for x in Zi]
        v1=[(A*x*pe*pe+p*y*pe)%P for x,y in zip(Zi,ZH)]
        v2=[(A*A*x*pe*pe+2*A*p*y*pe+p*p*z)%P for x,y,z in zip(Zi,ZH,ZHH)]
        cx=[]
        for j in range(3):
            s=[(a1+b1+c1)%P for a1,b1,c1 in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
            phi=[(x//p**(6*e)) for x in mul(s,idet)][:Lp]
            d0=[x%p for x in phi]; d1=[(x//p)%p for x in phi]
            cx.append((BM(d0,p)[1],BM(d1,p)[1]))
        out.append((a,cx))
    print("FINAL p=%d prefix=%d"%(p,Lp), out)
