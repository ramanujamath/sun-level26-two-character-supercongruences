import sys
from fractions import Fraction as Fr
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
X=Fr(1,11); Z=Fr(1,9); d1,d2=-39,13
if len(sys.argv)>1: X=Fr(1,18); Z=Fr(1,16); d1,d2=-2,5
def run(p):
    M=p; inv=lambda a: pow(a%M,-1,M)
    x=X.numerator*inv(X.denominator)%M; z=Z.numerator*inv(Z.denominator)%M
    fact=[1]*(2*p)
    for i in range(1,2*p): fact[i]=fact[i-1]*i%M
    H=[0]*p
    for k in range(1,p): H[k]=(H[k-1]+inv(k))%M
    C=lambda n,k: fact[n]*inv(fact[k]*fact[n-k])%M
    g=T0=T1=Tx=0
    for n in range(p):
        for i in range(n+1):
            for j in range(n+1):
                if i+j>=p: continue
                c=C(n,i)**2*C(n,j)**2*C(i+j,i)%M
                L=(2*H[i+j]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])%M
                w=c*pow(x,i+j,M)*pow(z,n,M)%M
                g=(g+w*L)%M; T0=(T0+w)%M; T1=(T1+n*w)%M; Tx=(Tx+(i+j)*w*inv(x))%M
    return g,T0,T1,Tx
for p in [q for q in range(17,110) if all(q%r for r in range(2,q))]:
    if p in (37,41,13): continue
    g,T0,T1,Tx=run(p); a,b=leg(d1,p),leg(d2,p)
    print(p,(a,b),"G",g,"T0",T0,"T1",T1,"Tx",Tx)
