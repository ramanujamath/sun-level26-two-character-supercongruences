import numpy as np, sys
from count2 import count
from trunc import primes, jac
from fractions import Fraction as Fr
from findg import cls
for (xn,xd,zn,zd) in ((1,11,1,10),(1,11,2,7),(1,18,1,7),(2,7,1,5),(1,5,1,6),(3,10,1,4)):
    x0=Fr(xn,xd); D=cls(-(1+2*x0)*(1-8*x0))
    ps=[p for p in primes(300) if p>13 and (xn*xd*zn*zd*D)%p and (1+2*x0).numerator%p and (1-8*x0).numerator%p]
    E=[]
    for p in ps:
        x=xn*pow(xd,-1,p)%p; z=zn*pow(zd,-1,p)%p
        E.append((count(p,x,z)-(p*p-6*p+18))/p)
    E=np.array(E); ch=np.array([jac(D%p,p) for p in ps])
    others=[abs(np.mean(E*np.array([jac(d%p,p) for p in ps]))) for d in (-1,2,-2,3,-3,5,7,-7,13,-13) if d!=D]
    print(f"x={xn}/{xd} z={zn}/{zd}: g-class D={D}: mean(E*chi_D)={np.mean(E*ch):.3f}  max |mean| over other chars={max(others):.3f}")
