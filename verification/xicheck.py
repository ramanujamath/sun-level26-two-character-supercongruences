from fractions import Fraction as Fr
from math import comb
import itertools, random
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def c(n,i,j): return C(n,i)**2*C(n,j)**2*C(i+j,i)
def v(q,p):
    q=Fr(q)
    if q==0: return 99
    a,b=q.numerator,q.denominator; r=0
    while a%p==0: a//=p; r+=1
    while b%p==0: b//=p; r-=1
    return r
random.seed(1)
for p in (5,7):
    bad=0; tests=0; mininteg=99
    for _ in range(4000):
        N0=(random.randrange(p),random.randrange(p),random.randrange(p))
        n1=random.randrange(0,12); i1=random.randrange(0,n1+1); j1=random.randrange(0,n1+1)
        if c(n1,i1,j1)==0: continue
        Xi=Fr(c(N0[0]+p*n1,N0[1]+p*i1,N0[2]+p*j1),c(n1,i1,j1))
        mininteg=min(mininteg,v(Xi,p))
        for r in (1,2):
            m=p**r
            for e in ((1,0,0),(0,1,0),(0,0,1),(0,1,1)):
                M1=(n1+m*e[0],i1+m*e[1],j1+m*e[2])
                if c(*M1)==0: continue
                Xi2=Fr(c(N0[0]+p*M1[0],N0[1]+p*M1[1],N0[2]+p*M1[2]),c(*M1))
                tests+=1
                if v(Xi2-Xi,p)<r: bad+=1
    print("p",p,": min v(Xi) =",mininteg,"; Lipschitz tests",tests,"failures",bad)
