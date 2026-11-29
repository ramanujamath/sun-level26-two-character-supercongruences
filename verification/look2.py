from trunc import S, primes, jac
from fractions import Fraction
cands=list({Fraction(a,b) for a in range(-3000,3001) for b in range(1,200)})
def get(A,B,x,m,bad,P,k):
    rs={}
    for p in primes(P):
        if p in bad: continue
        M=p**k; xi=pow(x,-1,M); mi=pow(m,-1,M)
        rs[p]=sum((A*n+B)*S(n,xi,M)*pow(mi,n,M) for n in range(p))%M
    return rs
d1=get(7,1,11,9,{2,3,11,13},110,3)
Ds=(-1,2,-2,3,-3,6,-6,13,-13,26,-26,39,-39,78,-78)
print("series1 p≡1 mod3 signs vs chars")
ps=[p for p in d1 if (d1[p]//p)%p in (1,p-1)]
for D in Ds:
    if all(((d1[p]//p)%p==1)==(jac(D%p,p)==1) for p in ps): print(" matches D=",D)
print("primes with ±1:",ps)
# mod p^3 check for those primes
for p in ps:
    r=d1[p]%p**3
    print(p, r, r-p**3, "  p*sign mod p^3?", (r-p)%p**3==0 or (r+p)%p**3==0)
