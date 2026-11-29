# CM congruence: c1*T0 + kappa'*Theta == p c1 chi_CM, Theta = T1 + t/(1+2t)^2 Tx (truncated curve derivative)
import sys
from fractions import Fraction as Fr
from math import comb
def isprime(n): return n>1 and all(n%d for d in range(2,int(n**.5)+1))
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
def red(q,M): return q.numerator*pow(q.denominator,-1,M)%M
t=Fr(int(sys.argv[1]),int(sys.argv[2])); A=int(sys.argv[3]); B=int(sys.argv[4]); cm=int(sys.argv[5]); x=t/(1+2*t)
Q=1+t+t*t; c1=B+A*t/(2*Q); kap=A*(1+t)*(1+2*t)/(2*Q)
print("t=",t," c1=",c1," kappa'=",kap," mu=kappa'/c1=",kap/c1 if c1 else None)
bad=[];n=0
for p in [q for q in range(11,int(sys.argv[6])) if isprime(q)]:
    if any(v.numerator%p==0 or v.denominator%p==0 for v in (t,x,1+2*t,1+4*t,Q,1-t,1+t)) or (c1 and c1.numerator%p==0): continue
    if cm!=1 and cm%p==0: continue
    M=p*p; xi=red(x,M); tz=red(t,M)
    T0=T1=Tx=0
    for k in range(p):
        s=sx=0
        for i in range(k+1):
            for j in range(k+1):
                c=comb(k,i)**2*comb(k,j)**2*comb(i+j,i)
                s+=c*pow(xi,i+j,M)
                if i+j>0: sx+=c*(i+j)*pow(xi,i+j-1,M)
        v=pow(tz,k,M); T0=(T0+s*v)%M; T1=(T1+k*s*v)%M; Tx=(Tx+sx*v)%M
    Th=(T1+red(t/(1+2*t)**2,M)*Tx)%M
    L=(red(c1,M)*T0+red(kap,M)*Th)%M; R=(p*red(c1,M)*leg(cm,p))%M
    n+=1
    if L!=R: bad.append(p)
print("CM congruence fails at",bad,"of",n)
