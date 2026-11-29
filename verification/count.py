import numpy as np, sys
from trunc import primes, jac
from math import isqrt
def count(p,x,z):
    # #{(u,v,w) in (F_p^*)^3 : z*Lambda_x(u,v,w)=1}
    w=np.arange(1,p,dtype=np.int64); winv=np.array([pow(int(a),-1,p) for a in w],dtype=np.int64)
    inv=[0]+[pow(a,-1,p) for a in range(1,p)]
    tot=0
    for u in range(1,p):
        A1=(1+x*(1+w)%p*inv[u])%p
        for v in range(1,p):
            L=(1+u)*(1+v)%p*A1%p*((1+x*(1+winv)%p*inv[v])%p)%p
            tot+=int(np.count_nonzero(z*L%p==1))
    return tot
def rep(p,a,b):
    for y in range(isqrt(p//b)+1):
        r=p-b*y*y
        if r%a==0 and isqrt(r//a)**2==r//a: return isqrt(r//a)
def cmtrace(p,forms):
    for a,b in forms:
        x=rep(p,a,b)
        if x is not None: return 4*a*x*x-2*p
    return 0
