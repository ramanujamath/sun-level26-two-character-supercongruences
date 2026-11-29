from fractions import Fraction as Fr
from math import comb
from trunc import jac
_B=[Fr(1)]
def bern(n):
    while len(_B)<=n:
        m=len(_B); _B.append(-sum(comb(m+1,j)*_B[j] for j in range(m))/(m+1))
    return _B[n]
def kron(D,a):
    # Kronecker symbol (D/a) for fundamental discriminant D, a>0
    from math import gcd
    if gcd(D,a)!=1: return 0
    r=1
    while a%2==0:
        a//=2
        if D%8 in (3,5): r=-r
    return r*jac(D%a,a) if a>1 else r
def fund(D):
    # squarefree D -> fundamental discriminant
    return D if D%4==1 else 4*D
def genB(k,D,p):
    # B_{k,chi_D} mod p, chi_D the quadratic character of Q(sqrt D)
    f=abs(fund(D)); bern(k)
    s=Fr(0)
    for a in range(1,f+1):
        c=kron(fund(D),a)
        if c==0: continue
        x=Fr(a,f)
        s+=c*sum(comb(k,j)*_B[j]*x**(k-j) for j in range(k+1))
    s*=Fr(f)**(k-1)
    return s.numerator*pow(s.denominator,-1,p)%p
