from scan import Svals
from trunc import primes, jac
from util import crtfit
from fractions import Fraction as Fr
pts={Fr(-1):(2,1),Fr(1):(60,31)}
Ds=[-1,2,-2,3,-3,5,-5,6,-6,7,-7,10,-10,11,-11,14,-14,15,-15,21,-21,22,-22,33,-33,42,-42,66,-66]
small=lambda a,b: abs(a)<10**6 and abs(b)<10**6
for t,(A,B) in pts.items():
    x=t/(1+2*t); data={}
    for p in primes(200):
        if p<5 or (x.numerator*x.denominator*t.numerator*t.denominator*(1+2*t).numerator*(1+4*t).numerator*A*B)%p==0: continue
        M=p*p
        xp=x.numerator*pow(x.denominator,-1,M)%M; zp=t.numerator*pow(t.denominator,-1,M)%M
        v=Svals(p,xp,zp,M); s=sum((A*n+B)*a for n,a in enumerate(v))%M
        data[p]=(s//p)%p
    sols=[]
    for D in Ds:
        res={}
        for sg in (1,-1):
            q=[(p,r) for p,r in data.items() if jac(D%p,p)==sg]
            (a,b),Mod=crtfit(q); res[sg]=Fr(a,b) if small(a,b) else None
        if None not in res.values():
            c0=(res[1]+res[-1])/2; c1=(res[1]-res[-1])/2
            sols.append((c0,D,c1))
    print(f"t={t} x={x} weight {A}k+{B}: sum ≡ p*(c0 + c1 (D/p)) with",sols[:2], " prediction D=", (1+4*t))
