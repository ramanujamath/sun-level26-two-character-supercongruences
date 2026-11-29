# p-adic analogue of the curve identity (1-t) zF_z = t F + t(1+t)/(1+2t) F_x at fixed x0=t/(1+2t), z0=t
import sys
from fractions import Fraction as Fr
from math import comb
from util import crtfit
def isprime(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
t=Fr(int(sys.argv[1]),int(sys.argv[2])); x=t/(1+2*t); cm=int(sys.argv[3]); c2=(1+4*t)
def red(q,M): return q.numerator*pow(q.denominator,-1,M)%M
res={}
for p in [q for q in range(11,int(sys.argv[4])) if isprime(q)]:
    if any(v.numerator%p==0 or v.denominator%p==0 for v in (t,x,1-t,1+t,1+2*t,c2,1+t+t*t)): continue
    M=p*p; xi=red(x,M); tz=red(t,M)
    T0=T1=Tx=0
    for k in range(p):
        s=sx=0
        for i in range(k+1):
            for j in range(k+1):
                c=comb(k,i)**2*comb(k,j)**2*comb(i+j,i)
                s+=c*pow(xi,i+j,M)
                if i+j>0: sx+=c*(i+j)*pow(xi,i+j-1,M)
        v=pow(tz,k,M); T0=(T0+s*v)%M; T1=(T1+k*s*v)%M; Tx=(Tx+sx*v)%M
    D=(red(1-t,M)*T1-red(t,M)*T0-red(t*(1+t)/(1+2*t),M)*Tx)%M
    res[p]=(D, leg(cm,p), leg(c2.numerator*c2.denominator,p), T0%p)
    print(p,"D mod p =",D%p," D/p mod p =",(D//p)%p if D%p==0 else '-', " chi_CM,chi2:",res[p][1:3]," T0 mod p:",T0%p,flush=True)
