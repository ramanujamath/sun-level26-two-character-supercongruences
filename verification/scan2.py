from scan import Svals
from trunc import primes
from util import ratrec
from fractions import Fraction as Fr
from math import gcd
import sys
def ratio_mod(t,p):
    x=t/(1+2*t)
    if (x.numerator*x.denominator*t.numerator*t.denominator*(1+2*t).numerator)%p==0: return None
    xp=x.numerator*pow(x.denominator,-1,p)%p; zp=t.numerator*pow(t.denominator,-1,p)%p
    v=Svals(p,xp,zp,p); T0=sum(v)%p; T1=sum(n*a for n,a in enumerate(v))%p
    return None if T0==0 else T1*pow(T0,-1,p)%p
small=[p for p in primes(80) if p>7]; check=[83,89,97,101,103]
def test(t):
    R=0;M=1
    for p in small:
        r=ratio_mod(t,p)
        if r is None: continue
        k=((r-R)*pow(M,-1,p))%p; R+=M*k; M*=p
    a,b=ratrec(R,M)
    if not(abs(a)<10**5 and abs(b)<10**5) or b==0: return None
    c=Fr(a,b)
    for p in check:
        r=ratio_mod(t,p)
        if r is None: continue
        if (c.numerator-r*c.denominator)%p: return None
    return c
if __name__=="__main__":
    B=int(sys.argv[1])
    for b in range(2,B):
        for a in (1,-1,2,-2,3,-3):
            if gcd(a,b)!=1: continue
            t=Fr(a,b)
            if t in (Fr(-1,4),Fr(-1,2)) : continue
            c=test(t)
            if c is not None: print("t=",t,"x=",t/(1+2*t)," T1/T0=",c,"  weight:",c.denominator,"k +",-c.numerator, flush=True)
    