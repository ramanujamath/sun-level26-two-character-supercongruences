# Test the all-order "mirror-map Lucas congruences" mod p:
#   F_p * (1/p) log(q^p/q^sigma)  ==  A_p*(theta_z log q)^sigma + B_p*(theta_x log q)^sigma   (mod p)
# for q = q_z = z exp(A/F) and q = q_x = x exp(G/(2F)); also Dwork integrality checks.
import sys, numpy as np
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); NZ=int(sys.argv[2]); K=7; MOD=p**K
SX=2*NZ+1
def zero(): return np.zeros((NZ,SX),dtype=object)
H=[Fr(0)]
for k in range(1,3*NZ+5): H.append(H[-1]+Fr(1,k))
def md(q):
    q=Fr(q); return q.numerator*pow(q.denominator,-1,MOD)%MOD
F=zero(); A2=zero(); G2=zero()   # A2 = p^2 * cA, G2 = p^2 * cG
for n in range(NZ):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j; c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            F[n,s]=(F[n,s]+c)%MOD
            al=4*H[n]-2*H[n-i]-2*H[n-j]; ga=2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j]
            A2[n,s]=(A2[n,s]+md(p*p*c*al))%MOD; G2[n,s]=(G2[n,s]+md(p*p*c*ga))%MOD
def mul(a,b):
    r=zero()
    for n1 in range(NZ):
        ra=a[n1]
        if not ra.any(): continue
        for n2 in range(NZ-n1):
            rb=b[n2]
            if not rb.any(): continue
            cv=np.convolve(ra,rb)[:SX]
            r[n1+n2]=(r[n1+n2]+cv)%MOD
    return r
def inv(a):  # a[0,0]=1
    r=zero(); r[0,0]=1
    # Newton-free: solve r = (1 - (a-1) r) iteratively by degree in z
    am=a.copy(); am[0,0]=0
    # need also x-dependence at z^0: a[0,s] for s>0 ; F[0]=1 only -> fine
    for n in range(1,NZ):
        acc=np.zeros(SX,dtype=object)
        for k in range(1,n+1):
            if a[k].any() and r[n-k].any(): acc=(acc+np.convolve(a[k],r[n-k])[:SX])%MOD
        r[n]=(-acc)%MOD
    return r
def thz(a): return (a*np.arange(NZ)[:,None])%MOD
def thx(a): return (a*np.arange(SX)[None,:])%MOD
def sig(a):
    r=zero()
    for n in range(0,(NZ+p-1)//p):
        for s in range(SX):
            if a[n,s] and p*n<NZ and p*s<SX: r[p*n,p*s]=a[n,s]
    return r
Fi=inv(F)
Fp=zero(); Ap=zero(); Bp=zero()
for n in range(p):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j; c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            Fp[n,s]+=c; Ap[n,s]+=md(c*(4*H[n]-2*H[n-i]-2*H[n-j])); Bp[n,s]+=md(c*(2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])/2)
Fp%=MOD; Ap%=MOD; Bp%=MOD
def report(name,R):   # R = p^2 * log(q/monomial)
    Jz=thz(R); Jx=thx(R)
    print(name,": theta_z log q integral:",bool((Jz%(p*p)==0).all()),"; theta_x:",bool((Jx%(p*p)==0).all()))
    E=(p*R-sig(R))%MOD     # p^2 * (p*log - sigma log)
    print("   Dwork: p*l - l^sigma divisible by p:",bool((E%(p**3)==0).all()))
    return Jz,Jx,E
R1=mul(A2,Fi)
Jz,Jx,E=report("q_z",R1)
one=zero(); one[0,0]=1
lhs=mul(Fp,(E//p**3)%MOD)%p
rhs=(mul(Ap,sig((one*p*p+Jz)//(p*p)%MOD))+mul(Bp,sig((Jx//(p*p))%MOD)))%p
bad=np.argwhere((lhs-rhs)%p!=0)
print("   mirror-Lucas q_z: mismatches",len(bad),"first",bad[:5].tolist(), " (tested z^n, n <",NZ,")")
R2=mul(G2,Fi)*pow(2,-1,MOD)%MOD
Jz,Jx,E=report("q_x",R2)
lhs=mul(Fp,(E//p**3)%MOD)%p
rhs=(mul(Ap,sig((Jz//(p*p))%MOD))+mul(Bp,sig((one*p*p+Jx)//(p*p)%MOD)))%p
bad=np.argwhere((lhs-rhs)%p!=0)
print("   mirror-Lucas q_x: mismatches",len(bad),"first",bad[:5].tolist())
