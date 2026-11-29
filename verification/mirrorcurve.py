from fractions import Fraction as Fr
from math import comb
N=16
H=[Fr(0)]
for k in range(1,3*N): H.append(H[-1]+Fr(1,k))
def inv_pow(s):
    return [Fr(comb(s+k-1,k)*(-2)**k) if s>0 else (Fr(1) if k==0 else Fr(0)) for k in range(N)]
F=[Fr(0)]*N; A=[Fr(0)]*N
for n in range(N):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j
            if n+s>=N: continue
            c=comb(n,i)**2*comb(n,j)**2*comb(s,i); al=4*H[n]-2*H[n-i]-2*H[n-j]
            ip=inv_pow(s)
            for k in range(N-n-s):
                F[n+s+k]+=c*ip[k]; A[n+s+k]+=c*al*ip[k]
def mul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(N)]
def inv(a):
    r=[Fr(0)]*N; r[0]=1/a[0]
    for k in range(1,N): r[k]=-sum(a[i]*r[k-i] for i in range(1,k+1))/a[0]
    return r
def exp_(a):  # a[0]=0
    r=[Fr(0)]*N; r[0]=Fr(1)
    da=[k*a[k] for k in range(N)]
    for k in range(1,N): r[k]=sum(da[i]*r[k-i] for i in range(1,k+1))/k
    return r
Q=mul([Fr(0),Fr(1)]+[Fr(0)]*(N-2), exp_(mul(A,inv(F))))   # q(t) = t exp(A/F)
# Hauptmodul X(q) = w/(1-w)^2, w = q prod ((1+q^{13n})/(1+q^n))^2
w=[Fr(0)]*N; w[1]=Fr(1)
for n in range(1,N):
    num=[Fr(0)]*N; num[0]=Fr(1)
    if 13*n<N: num[13*n]=Fr(1)
    den=[Fr(0)]*N; den[0]=Fr(1); den[n]=Fr(1)
    f=mul(num,inv(den)); w=mul(w,mul(f,f))
one=[Fr(1)]+[Fr(0)]*(N-1)
omw=[one[k]-w[k] for k in range(N)]
Xq=mul(w,inv(mul(omw,omw)))
# compose X(q(t))
def compose(f,g):  # f(g(t)), g[0]=0
    r=[Fr(0)]*N; p=one[:]
    for k in range(N):
        r=[r[i]+f[k]*p[i] for i in range(N)]
        p=mul(p,g)
    return r
print("X(q(t)) - t:",[c for c in [compose(Xq,Q)[k]-(1 if k==1 else 0) for k in range(N)]])
print("q(t) =",Q[:8])
