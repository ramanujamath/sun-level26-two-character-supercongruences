from math import comb
from fractions import Fraction
import sys
def primes(N):
    s=[1]*(N+1);s[0]=s[1]=0
    for i in range(2,int(N**.5)+1):
        if s[i]:s[i*i::i]=[0]*len(s[i*i::i])
    return [i for i in range(N+1) if s[i]]
def S(n,x,M):
    c=[comb(n,i)**2 %M for i in range(n+1)]
    tot=0
    for i in range(n+1):
        for j in range(n+1):
            tot+=c[i]*c[j]*comb(i+j,i)*pow(x,i+j,M)
    return tot%M
def jac(a,n):
    a%=n;r=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in(3,5):r=-r
        a,n=n,a
        if a%4==3 and n%4==3:r=-r
        a%=n
    return r if n==1 else 0
def run(A,B,x,m,bad,P,k=3):
    for p in primes(P):
        if p in bad: continue
        M=p**k
        xi=pow(x,-1,M); mi=pow(m,-1,M)
        s=sum((A*n+B)*S(n,xi,M)*pow(mi,n,M) for n in range(p))%M
        v=0;t=s
        while t%p==0 and v<k: t//=p; v+=1
        # residues r1 = s/p mod p^2
        r=(s//p)%(p*p) if s%p==0 else None
        print(p, "v=",v, "s/p mod p^2 =", r, " symmetric:", (r if r<=p*p//2 else r-p*p) if r is not None else None,
              {D:jac(D%p,p) if D>0 else jac(D%p,p) for D in (-1,2,-2,3,-3,13,-13,26,-26,39,-39,78,-78)} if False else "")
