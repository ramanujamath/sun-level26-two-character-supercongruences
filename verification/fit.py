import sys
sys.path.insert(0,'/home/claude/scratch')
from trunc import S, primes, jac
from math import isqrt
def ratrec(a,m):
    r0,r1=m,a%m; s0,s1=0,1
    while r1*r1*2>m:
        q=r0//r1; r0,r1=r1,r0-q*r1; s0,s1=s1,s0-q*s1
    return (r1,s1) if s1 else None
def data(A,B,x,m,bad,P,k):
    out={}
    for p in primes(P):
        if p in bad: continue
        M=p**k; xi=pow(x,-1,M); mi=pow(m,-1,M)
        out[p]=sum((A*n+B)*S(n,xi,M)*pow(mi,n,M) for n in range(p))%M
    return out
for name,(A,B,x,m,bad) in {'1':(7,1,11,9,{2,3,11,13}),'2':(1365,181,18,16,{2,3,13})}.items():
    d=data(A,B,x,m,bad,130,3)
    for D in (1,-1,2,-2,3,-3,6,-6,13,-13,26,-26,39,-39,78,-78):
        # mod p^2 fit: s/p mod p^2 = c*(D/p)
        for k in (1,2):
            M=1;R=0
            for p,s in d.items():
                if p<5 or jac(D%p,p)==0: continue
                v=(s//p)*jac(D%p,p) % p**k
                q=p**k
                # CRT
                t=((v-R)*pow(M,-1,q))%q; R+=M*t; M*=q
            rr=ratrec(R,M)
            if rr and abs(rr[0])<10**6 and abs(rr[1])<10**6:
                print(name,"D=",D,"mod p^%d"%(k+1),"c=",rr[0],"/",rr[1])
