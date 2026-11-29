import pickle
from fractions import Fraction as Fr
from math import comb
LA,LB=pickle.load(open('lambdas.pkl','rb')); Qp,b=pickle.load(open('regframe.pkl','rb'))
Z0=Fr(1,1089); ev=lambda p: sum(Fr(c)*Z0**i for i,c in enumerate(p))
b0,b1,b2=[ev(p) for p in b]; ZQ=Z0*ev(Qp)
def th(y): return [y[0]+b0*y[3]/ZQ, y[1]+b1*y[3]/ZQ, y[2]+b2*y[3]/ZQ, y[3]/ZQ]
TA,TB=th(LA),th(LB)
print("theta coords lambda_a:",[float(x) for x in TA]); print("theta coords lambda_b:",[float(x) for x in TB])
def isprime(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 1 if r==1 else -1
from util import crtfit
data={}
for p in [q for q in range(17,140) if isprime(q)]:
    M=p*p
    try: ta=[x.numerator*pow(x.denominator,-1,M)%M for x in TA]; tb=[x.numerator*pow(x.denominator,-1,M)%M for x in TB]
    except ValueError: continue
    if p in (29,): continue
    xi=pow(11,-1,M); zi=pow(9,-1,M)
    S=[0,0,0,0]
    for k in range(p):
        s=sum(comb(k,i)**2*comb(k,j)**2*comb(i+j,i)*pow(xi,i+j,M) for i in range(k+1) for j in range(k+1))%M
        v=s*pow(zi,k,M)%M
        for j in range(4): S[j]=(S[j]+pow(k,j,M)*v)%M
    Ta=sum(a*s for a,s in zip(ta,S))%M; Tb=sum(a*s for a,s in zip(tb,S))%M
    ca=leg(13,p); cb=leg(-39,p)
    if Ta%p or Tb%p: print(p,"not divisible by p:",Ta%p,Tb%p); continue
    data[p]=((Ta//p)*ca%p,(Tb//p)*cb%p)
    print(p,"T(lam_a)/(p chi13) =",data[p][0],"  T(lam_b)/(p chi-39) =",data[p][1],"  -9/26,35/26 mod p:",(-9*pow(26,-1,p))%p,(35*pow(26,-1,p))%p)
print("CRT a:",crtfit([(p,v[0]) for p,v in data.items()]))
print("CRT b:",crtfit([(p,v[1]) for p,v in data.items()]))
