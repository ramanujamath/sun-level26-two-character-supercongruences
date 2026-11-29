from fractions import Fraction as Fr
rs={17:12,19:12,23:10,31:29,47:26}
def q(l,p): return ((pow(l,p-1,p*p)-1)//p)%p
def crt(rs):
    N=1;x=0
    for p,r in rs: x=x+N*((r-x)*pow(N,-1,p)%p); N*=p
    return x%N,N
def small(a,N,H=60):
    for d in range(1,H):
        n=(a*d)%N
        if n>N//2: n-=N
        if abs(n)<H: return Fr(n,d)
for l in (2,3,5,7,11,13,37,41,-1):
    for d1 in [d for d in range(1,40) if all(d%p for p in rs)]:
        for n1 in range(-60,61):
            r1=Fr(n1,d1)
            if l==-1: qq=lambda p: 0
            else: qq=lambda p: q(l,p)
            res=[(p,(r-r1.numerator*pow(r1.denominator,-1,p)*qq(p))%p) for p,r in rs.items()]
            a,N=crt(res); r0=small(a,N)
            if r0 is not None: print("l",l,"r1",r1,"r0",r0)
    if l==-1: break
