import numpy as np
from count2 import count
from trunc import primes, jac
from fractions import Fraction as Fr
from findg import cls
for t in (Fr(1,7),Fr(1,10),Fr(2,9),Fr(1,20),Fr(3,11)):
    x=t/(1+2*t); z=t; D=cls(-(1+4*t)*(1-6*t))
    ps=[p for p in primes(300) if p>13 and (x.numerator*x.denominator*z.numerator*z.denominator*D*(1+4*t).numerator*(1-6*t).numerator)%p]
    E=[]
    for p in ps:
        xp=x.numerator*pow(x.denominator,-1,p)%p; zp=z.numerator*pow(z.denominator,-1,p)%p
        E.append((count(p,xp,zp)-(p*p-5*p+18))/p)
    E=np.array(E)
    m=lambda d: np.mean(E*np.array([jac(d%p,p) for p in ps]))
    others=sorted(((abs(m(d)),d) for d in (-1,2,-2,3,-3,5,-5,6,-6,7,-7,11,-11,13,-13) if d!=D),reverse=True)[:2]
    print(f"t={t}: D={D}  mean(E*chi_D)={m(D):.3f}   next best {[(round(a,2),d) for a,d in others]}")
