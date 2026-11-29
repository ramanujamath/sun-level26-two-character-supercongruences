# Tail Lucas congruences.  G_k = T_{p^k} F = z^{-p^k}(F - F_{<p^k}),  G_0 = T_1 F.
#   G_k == F_p G_{k-1}^s + p[A_p (th_z G_{k-1} + p^{k-1} G_{k-1})^s + B_p (th_x G_{k-1})^s]  (mod p^2)   [all orders]
# Defects D_k (k>=1) and D0 = F - (F_p F^s + p[A_p (th_z F)^s + B_p (th_x F)^s]).
# Test valuation of  D_k * F^s - D0 * G_{k-1}^s .
import sys, numpy as np
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); NZ=int(sys.argv[2]); KMAX=int(sys.argv[3]); E=KMAX+4; MOD=p**E
SH=p**KMAX
NT=NZ+SH+1; SX=2*NT+1
Fc=np.zeros((NT,SX),dtype=object)
for n in range(NT):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j; Fc[n,s]=(Fc[n,s]+comb(n,i)**2*comb(n,j)**2*comb(s,i))%MOD
def T(m): # shift by m, keep NZ rows, width SX
    r=np.zeros((NZ,SX),dtype=object); r[:]=Fc[m:m+NZ]; return r
def zero(): return np.zeros((NZ,SX),dtype=object)
def mul(a,b):
    r=zero()
    for n1 in range(NZ):
        if not a[n1].any(): continue
        for n2 in range(NZ-n1):
            if not b[n2].any(): continue
            r[n1+n2]=(r[n1+n2]+np.convolve(a[n1],b[n2])[:SX])%MOD
    return r
def thz(a): return (a*np.arange(NZ)[:,None])%MOD
def thx(a): return (a*np.arange(SX)[None,:])%MOD
def sig(a):
    r=zero()
    for n in range(NZ):
        if p*n>=NZ: break
        for s in range(SX):
            if a[n,s] and p*s<SX: r[p*n,p*s]=a[n,s]
    return r
H=[Fr(0)]
for k in range(1,3*p): H.append(H[-1]+Fr(1,k))
def md(q): q=Fr(q); return q.numerator*pow(q.denominator,-1,MOD)%MOD
Fp=zero();Ap=zero();Bp=zero()
for n in range(p):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j;c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            Fp[n,s]+=c; Ap[n,s]+=md(c*(4*H[n]-2*H[n-i]-2*H[n-j])); Bp[n,s]+=md(c*(2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])/2)
Fp%=MOD;Ap%=MOD;Bp%=MOD
def ell(Hs,shift):
    return (mul(Fp,sig(Hs))+p*(mul(Ap,sig((thz(Hs)+shift*Hs)%MOD))+mul(Bp,sig(thx(Hs)))))%MOD
F=T(0)
D0=(F-ell(F,0))%MOD
def val(a):
    v=E
    for x in a.flat:
        if x%MOD:
            x=int(x); w=0
            while x%p==0: x//=p; w+=1
            v=min(v,w)
    return v
print("p",p,"v(D0) =",val(D0))
Gprev=T(1)
for k in range(1,KMAX+1):
    Gk=T(p**k)
    Dk=(Gk-ell(Gprev,p**(k-1)))%MOD
    X=(mul(Dk,sig(F))-mul(D0,sig(Gprev)))%MOD
    print(" k=%d: v(D_k)=%d, v(D_k F^s - D0 G_{k-1}^s)=%d   (want >= k+1=%d)"%(k,val(Dk),val(X),k+1))
    Gprev=Gk
