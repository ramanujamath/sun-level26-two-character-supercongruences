# mod p^2 Lucas congruence for binomials, with carries
from math import comb
def inv(a,p): return pow(a%p,-1,p)
def e(b,m,p):
    # [x^m] (1+x)^b g(x), g = sum_{k=1}^{p-1} (-1)^{k-1} x^k/k  (mod p)
    s=0
    for k in range(1,p):
        if 0<=m-k<=b: s+= (-1)**(k-1)*inv(k,p)*comb(b,m-k)
    return s%p
def C(n,k): return comb(n,k) if 0<=k<=n else 0
def lucas2(N,K,p):
    a,b=divmod(N,p); c,d=divmod(K,p)
    main=C(a,c)*C(b,d)
    corr=a*(C(a-1,c)*e(b,d,p)+C(a-1,c-1)*e(b,p+d,p)) if a>0 else 0
    return (main+p*corr)%(p*p)
if __name__=="__main__":
    bad=0
    for p in [5,7,11,13]:
        for N in range(p*p):
            for K in range(N+1):
                if comb(N,K)%(p*p)!=lucas2(N,K,p): bad+=1
    print("binomial mod p^2 failures:",bad)
