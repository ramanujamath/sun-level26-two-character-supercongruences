from scan import Svals
from trunc import primes, jac
from math import isqrt
from fractions import Fraction as Fr
def rep(p,a,b):
    for y in range(isqrt(p//b)+1):
        r=p-b*y*y
        if r%a==0 and isqrt(r//a)**2==r//a: return isqrt(r//a)
t=Fr(1,4); x=t/(1+2*t)
badw=badu=0; n=0; p3=[]
for p in primes(300):
    if p<5: continue
    M=p**3; xp=x.numerator*pow(x.denominator,-1,M)%M; zp=t.numerator*pow(t.denominator,-1,M)%M
    v=Svals(p,xp,zp,M)
    w=sum((924*k+337)*a for k,a in enumerate(v))%M
    pred=p*(425-88*jac(2,p))
    badw+= (w-pred)%(p*p)!=0
    p3.append((w-pred)%M==0)
    u=sum(v)%(p*p)
    if jac(-22%p,p)==-1: badu+= u!=0
    else:
        for a,b in ((1,22),(2,11)):
            xx=rep(p,a,b)
            if xx is not None: badu+= (u-(4*a*xx*xx-2*p))%(p*p)!=0; break
    n+=1
print("primes tested",n,"weighted mod p^2 failures",badw,"unweighted (Sun 4.12) failures",badu,"mod p^3 holds at",sum(p3),"primes")
