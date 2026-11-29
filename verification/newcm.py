from scan import Svals
from trunc import primes, jac
from util import crtfit
from fractions import Fraction as Fr
import itertools
pts={Fr(-1,3):(28,17),Fr(1,5):(124,43),Fr(1,4):(924,337),Fr(-1,4):(676,329),Fr(1,9):(7,1),Fr(1,16):(1365,181)}
Ds=[1,-1,2,-2,3,-3,5,-5,6,-6,7,-7,10,-10,13,-13,14,-14,15,-15,21,-21,26,-26,30,-30,35,-35,39,-39,42,-42,65,-65,70,-70,78,-78,105,-105,130,-130]
for t,(A,B) in pts.items():
    x=t/(1+2*t); data={}
    for p in primes(200):
        if p<5 or (x.numerator*x.denominator*t.numerator*t.denominator*(1+2*t).numerator*(1+4*t).numerator*A*B)%p==0: continue
        M=p*p
        xp=x.numerator*pow(x.denominator,-1,M)%M; zp=t.numerator*pow(t.denominator,-1,M)%M
        v=Svals(p,xp,zp,M); s=sum((A*n+B)*a for n,a in enumerate(v))%M
        if s%p: data[p]=None
        else: data[p]=(s//p)%p
    bad=[p for p,v in data.items() if v is None]
    data={p:v for p,v in data.items() if v is not None}
    # single character fit
    sols=[]
    for D in Ds:
        (a,b),Mod=crtfit([(p,r*jac(D%p,p)%p) for p,r in data.items() if jac(D%p,p)])
        if abs(a)<10**6 and abs(b)<10**6: sols.append(('single',D,Fr(a,b)))
    # two-character fit c1(D1/p)+c2(D2/p) via 4 classes
    if not sols:
        for D1,D2 in itertools.combinations(Ds[1:],2):
            vals={}
            ok=True
            for s1,s2 in itertools.product((1,-1),repeat=2):
                q=[(p,r) for p,r in data.items() if jac(D1%p,p)==s1 and jac(D2%p,p)==s2]
                if len(q)<4: ok=False;break
                (a,b),Mod=crtfit(q)
                if not (abs(a)<10**6 and abs(b)<10**6): ok=False;break
                vals[(s1,s2)]=Fr(a,b)
            if ok:
                c1=(vals[(1,1)]-vals[(-1,1)])/2; c2=(vals[(1,1)]-vals[(1,-1)])/2
                if vals[(-1,-1)]==-c1-c2 and c1 and c2: sols.append(('two',D1,c1,D2,c2))
    cls=(1+4*t)
    print(f"t={t} (x={x}, z={t}) weight {A}k+{B}; 1+4t={cls}; not divisible by p at {bad}; fits: {sols[:3]}",flush=True)
