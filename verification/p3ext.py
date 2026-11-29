from scan import Svals
from trunc import primes, jac
from fractions import Fraction as Fr
import pickle, sys
rows={'r15':(Fr(1,5),124,43,{1:Fr(53),5:Fr(-10)}),
      'q14':(Fr(1,4),924,337,{1:Fr(425),2:Fr(-88)}),
      'one':(Fr(1),60,31,{1:Fr(41),5:Fr(-10)})}
out=pickle.load(open('p3data.pkl','rb'))
name=sys.argv[1]; lo,hi=int(sys.argv[2]),int(sys.argv[3])
t,A,B,ch=rows[name]; x=t/(1+2*t)
for p in primes(hi):
    if p<lo or (x.numerator*x.denominator*t.numerator*t.denominator*(1+2*t).numerator*(1+4*t).numerator*A*B)%p==0: continue
    M=p**3
    xp=x.numerator*pow(x.denominator,-1,M)%M; zp=t.numerator*pow(t.denominator,-1,M)%M
    v=Svals(p,xp,zp,M); s=sum((A*k+B)*a for k,a in enumerate(v))%M
    pred=sum(c.numerator*pow(c.denominator,-1,M)*jac(D%p,p) for D,c in ch.items())*p%M
    r=(s-pred)%M
    out[name][p]=None if r%(p*p) else (r//(p*p))%p
pickle.dump(out,open('p3data.pkl','wb'))
print(name,'done up to',hi,len(out[name]))
