from fractions import Fraction as Fr
from math import comb
def S(k,x):
    return sum(comb(k,i)**2*comb(k,j)**2*comb(i+j,i)*x**(i+j) for i in range(k+1) for j in range(k+1))
def leg(a,p):
    a%=p
    if a==0: return 0
    return 1 if pow(a,(p-1)//2,p)==1 else -1
def primes(a,b):
    return [n for n in range(a,b) if all(n%d for d in range(2,int(n**.5)+1))]
import sys
res=[]
for p in primes(17,140):
    if p in (2,3,5,7,11,13,17): continue
    m=p**3
    x=Fr(1,11); s1=Fr(0)
    # mod p^3 computation via modular arithmetic
    inv11=pow(11,-1,m); inv9=pow(9,-1,m)
    tot=0
    for k in range(p):
        Sk=sum(comb(k,i)**2*comb(k,j)**2*comb(i+j,i)*pow(inv11,i+j,m) for i in range(k+1) for j in range(k+1))%m
        tot=(tot+(7*k+1)*Sk*pow(inv9,k,m))%m
    rhs=(p*(35*leg(-39,p)-9*leg(13,p))*pow(26,-1,m))%m
    d=(tot-rhs)%m
    assert d%(p*p)==0,(p,d%p,d%(p*p))
    res.append((p,(d//(p*p))%p))
print(res)
import pickle; pickle.dump(res,open('p3_19.pkl','wb'))
