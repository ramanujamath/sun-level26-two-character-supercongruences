import pickle,sys,os
from fractions import Fraction as Fr
from math import comb
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 1 if r==1 else -1
def S(n,x): return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*x**(i+j) for i in range(n+1) for j in range(n+1))
ser=sys.argv[1]
if ser=='1': x,t,A,B,c1,d1,d2,pr,dirn=Fr(1,11),Fr(1,9),7,1,Fr(35,26),-39,13,(17,19,23,31,47,53),'.'
else: x,t,A,B,c1,d1,d2,pr,dirn=Fr(1,18),Fr(1,16),1365,181,Fr(221),-2,5,(19,23,37),'s2'
LA,LB=pickle.load(open(os.path.join(dirn,'lambdas.pkl'),'rb'))
print("w =",[a+b for a,b in zip(LA,LB)])
m=lambda q,M: q.numerator*pow(q.denominator,-1,M)%M
for p in pr:
    fn=os.path.join(dirn,f'cmPhi_{p}.pkl')
    if not os.path.exists(fn): print(p,'no pkl'); continue
    M=p*p; Phi,T,Tinv=pickle.load(open(fn,'rb'))
    Psi=[[sum(Phi[i][k]*T[k][j] for k in range(4))%M for j in range(4)] for i in range(4)]
    w=[m(Fr(a+b),M) for a,b in zip(LA,LB)]
    w0=sum(w[k]*Psi[k][0] for k in range(4))%M
    sun=m(sum((A*k+B)*S(k,x)*t**k for k in range(p)),M)
    corr=((sun-w0)%M)
    assert corr%p==0; corr//=p
    for nm,L in (("LA",LA),("LB",LB)):
        pass
    a,b=leg(d1,p),leg(d2,p)
    pred=[m(c1-L[0],p)*(a-b)%p for L in (LA,LB)]
    print(p,(a,b),"corr",corr,"pred(c1-LA0)(chiCM-chi2), (c1-LB0)(..)",pred)
