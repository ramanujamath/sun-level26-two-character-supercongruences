from trunc import S, primes, jac
from fractions import Fraction
cands=[Fraction(a,b) for a in range(-400,401) for b in (1,2,3,4,5,6,8,9,10,11,12,13,16,18,20,22,24,26,27,32,33,36,39,44,48,52,64,65,72,99,104,121,143)]
cands=list(set(cands))
for name,(A,B,x,m,bad) in {'1':(7,1,11,9,{2,3,11,13}),'2':(1365,181,18,16,{2,3,13})}.items():
    rs={}
    for p in primes(110):
        if p in bad: continue
        M=p**2; xi=pow(x,-1,M); mi=pow(m,-1,M)
        s=sum((A*n+B)*S(n,xi,M)*pow(mi,n,M) for n in range(p))%M
        rs[p]=(s//p)%p
    print(name,rs)
    for D in (1,-1,2,-2,3,-3,6,-6,13,-13,26,-26,39,-39,78,-78):
        hits=[c for c in cands if all((c.numerator*pow(c.denominator,-1,p)*jac(D%p,p)-r)%p==0 for p,r in rs.items() if c.denominator%p and jac(D%p,p))]
        if hits: print(" D",D,sorted(hits,key=lambda c:abs(c.numerator)+c.denominator)[:5])
