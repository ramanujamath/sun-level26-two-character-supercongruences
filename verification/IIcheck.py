import pickle
from fractions import Fraction as Fr
from math import comb
LA,LB=pickle.load(open('lambdas.pkl','rb'))
print("LA",LA); print("LB",LB)
def S(n,x):
    return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*x**(i+j) for i in range(n+1) for j in range(n+1))
def Sd(n,x):
    return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*(i+j)*x**(i+j-1) for i in range(n+1) for j in range(n+1) if i+j>0)
x=Fr(1,11); t=Fr(1,9)
def m2(q,M): return q.numerator*pow(q.denominator,-1,M)%M
for p in (17,19,23,31,47):
    M=p*p
    T0=sum(S(k,x)*t**k for k in range(p)); T1=sum(k*S(k,x)*t**k for k in range(p)); Tx=sum(Sd(k,x)*t**k for k in range(p))
    Th=T1+t/(1+2*t)**2*Tx
    II=m2(7*T0+22*Th,M)
    Phi,T,Tinv=pickle.load(open(f'cmPhi_{p}.pkl','rb'))
    Psi=[[sum(Phi[i][k]*T[k][j] for k in range(4))%M for j in range(4)] for i in range(4)]
    for nm,L in (("a",LA),("b",LB)):
        v=[m2(Fr(c),M) for c in L]
        w0=sum(v[k]*Psi[k][0] for k in range(4))%M
        w0b=sum(v[k]*Phi[k][0] for k in range(4))%M
        # find mu with w0 = mu*II mod p^2 
        print(p,nm,"vPsi_0",w0,"vPhi_0",w0b,"II",II, "T0",m2(T0,M),"Th",m2(Th,M))
