# check B_k^inf-(1-3x)F = -(1+4t)^(-1/2), B_i^inf+(1-x)F = (1+4t)^(-1/2) on x=t/(1+2t), to order N, mod a large prime
import sys
from math import comb
L=(1<<61)-1; N=int(sys.argv[1])
inv=lambda a: pow(a%L,L-2,L)
Hm=[0]
for k in range(1,N+2): Hm.append((Hm[-1]+inv(k))%L)
# x = t/(1+2t) series
xs=[0]*(N+1)
for m in range(1,N+1): xs[m]=(-2)**(m-1)%L
def mul(a,b):
    r=[0]*(N+1)
    for i,u in enumerate(a):
        if u:
            for j in range(N+1-i): r[i+j]=(r[i+j]+u*b[j])%L
    return r
xp=[[1]+[0]*N]
for s in range(1,2*N+2): xp.append(mul(xp[-1],xs))
F=[0]*(N+1);Bk=[0]*(N+1);Bi=[0]*(N+1)
for k in range(N+1):
    for i in range(k+1):
        for j in range(k+1):
            s=i+j
            if s+k>N: continue
            c=comb(k,i)**2*comb(k,j)**2*comb(s,i)%L
            # monomial x^s t^k ; b = x + (1-x)s - (1-3x)k = (s-k) + x(1-s+3k)
            base=[0]*(N+1)
            for m in range(N+1-k): base[m+k]=xp[s][m]
            xb=[0]*(N+1)
            for m in range(N+1-k): xb[m+k]=xp[s+1][m] if s+1<len(xp) else 0
            bmon=[((s-k)*u+(1-s+3*k)*v)%L for u,v in zip(base,xb)]
            wk=(4*Hm[k]-2*Hm[k-i]-2*Hm[k-j])%L; wi=(2*Hm[k-i]-3*Hm[i]+Hm[s])%L
            for m in range(N+1):
                F[m]=(F[m]+c*base[m])%L
                Bk[m]=(Bk[m]+c*wk*bmon[m])%L; Bi[m]=(Bi[m]+c*wi*bmon[m])%L
one=[1]+[0]*N
lhs1=[(a-b)%L for a,b in zip(Bk,mul([(o-3*x)%L for o,x in zip(one,xs)],F))]
lhs2=[(a+b)%L for a,b in zip(Bi,mul([(o-x)%L for o,x in zip(one,xs)],F))]
r=[comb(2*m,m)*(-1)**m%L for m in range(N+1)]
print("order",N,"identity 1:",all((a+b)%L==0 for a,b in zip(lhs1,r)),"identity 2:",all((a-b)%L==0 for a,b in zip(lhs2,r)))
