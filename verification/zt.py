from fractions import Fraction as Fr
import pickle
from trunc import primes, jac
from look3 import crtfit
Z=pickle.load(open('Z.pkl','rb'))
def ab(A,B,t):
    r=1+2*t; den=2*(1+t+t*t)
    a=(t*r+(1+t)*r*2*t)/den; b=(1+t)*r*r/den   # H = a Z + b thetaZ
    return A*a+B*r, A*b   # A H + B G = alpha Z + beta thetaZ
for name,(A,B,t,chars,bad) in {'1':(7,1,Fr(1,9),(-39,13),{2,3,11,13}),'2':(1365,181,Fr(1,16),(-2,5),{2,3,5,13})}.items():
    al,be=ab(A,B,t); print(name,"alpha,beta=",al,be)
    data={}
    for p in primes(230):
        if p in bad: continue
        M=p**3
        ti=t.numerator*pow(t.denominator,-1,M)
        s=sum((be.numerator*pow(be.denominator,-1,M)*n+al.numerator*pow(al.denominator,-1,M))*Z[n]*pow(ti,n,M) for n in range(p))%M
        data[p]=s
    print(" valuations:",{p:(0 if s%p else (1 if s%(p*p) else 2)) for p,s in data.items()})
    for D in (1,)+chars+(chars[0]*chars[1],):
        (a,b),M=crtfit([(p,((s//p)%p)*jac(D%p,p)%p) for p,s in data.items() if s%p==0])
        if abs(a*b)<10**10: print(" mod p^2: sum/p ≡",Fr(a,b),"*(",D,"/p)")
    for D in chars:
      for E in chars:
        if D>=E: continue
        # fit c1 (D/p)+c2 (E/p): split classes
        res=[]
        for s1 in (1,-1):
            for s2 in (1,-1):
                qs=[(p,(s//p)%p) for p,s in data.items() if s%p==0 and jac(D%p,p)==s1 and jac(E%p,p)==s2]
                (a,b),M=crtfit(qs); res.append(((s1,s2),Fr(a,b) if abs(a*b)<10**8 else None))
        print(" class fit",D,E,res)
