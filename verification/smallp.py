# Direct check of Sun's two congruences modulo p^2 at the small primes excluded from the main argument.
from math import comb
def leg(a,p):
    a%=p
    return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
def S(k,xi,m): return sum(comb(k,i)**2*comb(k,j)**2*comb(i+j,i)*pow(xi,i+j,m) for i in range(k+1) for j in range(k+1))%m
cases=[("(7k+1)S_k(1/11)/9^k",7,1,11,9,lambda p:(p*(35*leg(-39,p)-9*leg(13,p)),26),[5,7]),
       ("(1365k+181)S_k(1/18)/16^k",1365,181,18,16,lambda p:(p*(221*leg(-2,p)-40*leg(5,p)),1),[5,7,11,13,17])]
for name,A,B,x,z,rhs,ps in cases:
    for p in ps:
        m=p*p; xi=pow(x,-1,m); zi=pow(z,-1,m)
        tot=sum((A*k+B)*S(k,xi,m)*pow(zi,k,m) for k in range(p))%m
        num,den=rhs(p); r=(num*pow(den,-1,m))%m
        print(name,"p=%d:"%p,"holds" if tot==r else "FAILS")
