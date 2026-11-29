from trunc import primes, jac
from util import ratrec
from fractions import Fraction as Fr
from math import comb
import sys
def Svals(p,x,z,M):
    out=[]; zz=1
    for n in range(p):
        c=[comb(n,i)**2%M for i in range(n+1)]
        xp=[pow(x,k,M) for k in range(2*n+1)]
        s=0
        for i in range(n+1):
            ci=c[i]
            for j in range(n+1): s+=ci*c[j]*comb(i+j,i)*xp[i+j]
        out.append(s*zz%M); zz=zz*z%M
    return out
def ratio(t,ps):
    x=t/(1+2*t); R=0; Mod=1
    for p in ps:
        if (x.numerator*x.denominator*t.numerator*t.denominator*(1+2*t).numerator)%p==0: continue
        xp=x.numerator*pow(x.denominator,-1,p)%p; zp=t.numerator*pow(t.denominator,-1,p)%p
        v=Svals(p,xp,zp,p); T0=sum(v)%p; T1=sum(n*a for n,a in enumerate(v))%p
        if T0==0: continue
        r=T1*pow(T0,-1,p)%p
        tt=((r-R)*pow(Mod,-1,p))%p; R+=Mod*tt; Mod*=p
    a,b=ratrec(R,Mod)
    return Fr(a,b) if abs(a)*abs(b)*1000<Mod else None
ps=[p for p in primes(110) if p>7]
if __name__=="__main__":
  import sys
  lo,hi=int(sys.argv[1]),int(sys.argv[2])
  for n in range(lo,hi):
    for t in (Fr(1,n),Fr(-1,n)):
      r=ratio(t,[p for p in primes(110) if p>7])
      if r is not None: print("t=",t," T1/T0 =",r,flush=True)
