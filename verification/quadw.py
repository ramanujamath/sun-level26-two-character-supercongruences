from trunc import S, primes, jac
from look3 import crtfit
from fractions import Fraction as Fr
def T(x,m,p,k,js=(0,1,2,3)):
    M=p**k; xi=pow(x,-1,M); mi=pow(m,-1,M)
    vals=[S(n,xi,M)*pow(mi,n,M)%M for n in range(p)]
    return [sum(pow(n,j,M)*v for n,v in enumerate(vals))%M for j in js]
for name,(x,m,bad) in {'1':(11,9,{2,3,5,11,13}),'2':(18,16,{2,3,5,13})}.items():
    D={p:T(x,m,p,2) for p in primes(150) if p not in bad}
    for j in (1,2,3):
        vals=[(p,t[j]*pow(t[0],-1,p)%p) for p,t in D.items() if t[0]%p]
        (a,b),M=crtfit(vals)
        print(name,f"T{j}/T0 mod p rational?", Fr(a,b) if abs(a*b)<10**12 else "no")
