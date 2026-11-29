# Curve congruence (C) of Proposition prop:curveB: the omega-frame Frobenius first row on V3 along the
# level-26 curve (lift t->t^p, Lambda_C diagonal by Theorem thm:L01zero) versus T0(t)=sum_{k<p} S_k(t/(1+2t)) t^k.
# Prints whether phi_0 = T0 mod p^2 on all computed coefficients, phi_2 = 0 mod p^2, phi_1 = 0 mod p.
# Usage: python3 curvecong.py p N   (needs lam01b.py in the same directory)
# curve Frobenius first row in the frame of omega itself (period y=(1+2t)Z), lift t->t^p, a=0; compare with T0, Theta
import sys,runpy,io,contextlib
from math import comb
pp,NN=sys.argv[1],sys.argv[2]
sys.argv=['lam01b.py',pp,NN]
with contextlib.redirect_stdout(io.StringIO()): import os; G=runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)),'lam01b.py'))
p=G['p'];N=G['N'];mul=G['mul'];inv=G['inv'];P=G['P'];pS=G['pS'];Zi=G['Zi'];W1=G['W1'];th=G['th'];sig=G['sig']
p2=p*p
Y=mul(Zi,[1,2]+[0]*(N-2)); YH=mul(W1,[1,2]+[0]*(N-2))   # y, p^S y h
YHH=mul(mul(YH,YH),inv(Y))
w0=[(x*pS*pS)%P for x in Y]; w1=[(x*pS)%P for x in YH]; w2=YHH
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
det=[(x//pS**6)%P for x in det]; idet=inv(det)
v0=[(x*pS*pS)%P for x in Y]; v1=[(p*y*pS)%P for y in YH]; v2=[(p*p*z)%P for z in YHH]
phi=[]
for j in range(3):
    s=[(a+b+c)%P for a,b,c in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
    phi.append([(x//pS**6)%p2 for x in mul(s,idet)])
one=[1]+[0]*(N-1)
xs=mul([0,1]+[0]*(N-2),inv([1,2]+[0]*(N-2)))
xp=[one]
for k in range(1,2*p): xp.append(mul(xp[-1],xs))
T0=[0]*N; tn=one
for n in range(p):
    Sn=[0]*N
    for i in range(n+1):
        for j in range(n+1):
            c=comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
            Sn=[(a+c*b)%P for a,b in zip(Sn,xp[i+j])]
    T0=[(a+b)%P for a,b in zip(T0,mul(Sn,tn))]
    tn=mul(tn,[0,1]+[0]*(N-2))
L=N-p-5
d=[(a-b)%p2 for a,b in zip(phi[0][:L],T0[:L])]
nz=[k for k,x in enumerate(d) if x]
print(p,"phi^(omega)_0 - T0 mod p^2: nonzero at",nz[:5],"count",len(nz),"of",L)
print(p,"phi^(omega)_2 mod p^2 zero:",all(x==0 for x in phi[2][:L]), " phi^(omega)_1 mod p zero:",all(x%p==0 for x in phi[1][:L]))
