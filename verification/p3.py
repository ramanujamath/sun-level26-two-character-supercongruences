from scan import Svals
from trunc import primes, jac
from fractions import Fraction as Fr
import pickle, sys
rows={'s1':(Fr(1,9),7,1,{-39:Fr(35,26),13:Fr(-9,26)}),
      's2':(Fr(1,16),1365,181,{-2:Fr(221),5:Fr(-40)}),
      'm13':(Fr(-1,3),28,17,{1:Fr(11),-3:Fr(6)}),
      'r15':(Fr(1,5),124,43,{1:Fr(53),5:Fr(-10)}),
      'q14':(Fr(1,4),924,337,{1:Fr(425),2:Fr(-88)}),
      'one':(Fr(1),60,31,{1:Fr(41),5:Fr(-10)})}
out={}
PM=int(sys.argv[1])
for name,(t,A,B,ch) in rows.items():
    x=t/(1+2*t); d={}
    for p in primes(PM):
        if p<5 or (x.numerator*x.denominator*t.numerator*t.denominator*(1+2*t).numerator*(1+4*t).numerator*A*B)%p==0: continue
        if any(c.denominator%p==0 for c in ch.values()): continue
        M=p**3
        xp=x.numerator*pow(x.denominator,-1,M)%M; zp=t.numerator*pow(t.denominator,-1,M)%M
        v=Svals(p,xp,zp,M); s=sum((A*k+B)*a for k,a in enumerate(v))%M
        pred=sum(c.numerator*pow(c.denominator,-1,M)*jac(D%p,p) for D,c in ch.items())*p%M
        r=(s-pred)%M
        d[p]=None if r%(p*p) else (r//(p*p))%p
    out[name]=d
    print(name,{p:v for p,v in list(d.items())[:14]},flush=True)
pickle.dump(out,open('p3data.pkl','wb'))
