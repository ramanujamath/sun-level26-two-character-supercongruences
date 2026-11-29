# (II) at t=1/9 and t=1/16:  7T0+22Theta = 7p(-39/p),  13T0+45Theta = 13p(-2/p)  mod p^2, all good p<110
from fractions import Fraction as Fr
from math import comb
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
def isp(n): return n>1 and all(n%k for k in range(2,int(n**.5)+1))
for t,(a,b),d,S in ((Fr(1,9),(7,22),-39,{2,3,5,7,11,13}),(Fr(1,16),(13,45),-2,{2,3,5,7,13})):
    x=t/(1+2*t); bad=[]
    for p in [q for q in range(5,110) if isp(q) and q not in S]:
        M=p*p; m=lambda q: q.numerator*pow(q.denominator,-1,M)%M
        xm=m(x); tm=m(t); T0=T1=Tx=0
        for k in range(p):
            for i in range(k+1):
                for j in range(k+1):
                    c=comb(k,i)**2*comb(k,j)**2*comb(i+j,i)%M
                    w=c*pow(xm,i+j,M)*pow(tm,k,M)%M
                    T0+=w; T1+=k*w; Tx+=(i+j)*w*pow(xm,-1,M)
        Th=(T1+m(t/(1+2*t)**2)*Tx)%M
        if (a*T0+b*Th-a*p*leg(d,p))%M: bad.append(p)
    print(t,"failures:",bad)
