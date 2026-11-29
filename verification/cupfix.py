import pickle, sys
from fractions import Fraction as Fr
coef=pickle.load(open('exactA.pkl','rb')); Qp,b=pickle.load(open('regframe.pkl','rb'))
def Amat(Z):
    A=[[Fr(0)]*4 for _ in range(4)]
    for a in range(4):
        for bb in range(a,4):
            v=sum(coef.get((a,bb,e),Fr(0))*Z**e for e in range(15))
            if a!=bb: v/=2
            A[a][bb]=A[bb][a]=v
    return A
def inv(M):
    n=4; A=[M[i][:]+[Fr(1 if i==j else 0) for j in range(n)] for i in range(n)]
    for c in range(n):
        pr=next(r for r in range(c,n) if A[r][c]!=0); A[c],A[pr]=A[pr],A[c]
        pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(n):
            if r!=c: f=A[r][c]; A[r]=[x-f*y for x,y in zip(A[r],A[c])]
    return [r[n:] for r in A]
def Jreg(Z):
    ev=lambda p: sum(Fr(c)*Z**i for i,c in enumerate(p))
    b0,b1,b2=[ev(p) for p in b]; ZQ=Z*ev(Qp)
    R=[[1,0,0,0],[0,1,0,0],[0,0,1,0],[b0/ZQ,b1/ZQ,b2/ZQ,1/ZQ]]
    Ji=inv(Amat(Z))
    return [[sum(R[i][k]*Ji[k][l]*R[j][l] for k in range(4) for l in range(4)) for j in range(4)] for i in range(4)]
def mm(A,B,M): return [[sum(A[i][k]*B[k][j] for k in range(4))%M for j in range(4)] for i in range(4)]
def tr(A): return [list(r) for r in zip(*A)]
p=int(sys.argv[1]); M2=p*p
Phi,T,Tinv=pickle.load(open(f'cmPhi_{p}.pkl','rb'))
Z0=Fr(1,1089)
red=lambda x: x.numerator*pow(x.denominator,-1,M2)%M2
J0r=[[red(x) for x in r] for r in Jreg(Z0)]
# Z0^p as residue: use rational representative of z0^p mod p^2
z0=red(Z0); z0p=pow(z0,p,M2)
Jp=[[red(x) for x in r] for r in Jreg(Fr(z0p))]
print("J(Z0) mod p:",[[x%p for x in r] for r in J0r])
for nm,Psi in (("Phi",Phi),("PhiT",mm(Phi,T,M2)),("PhiTinv",mm(Phi,Tinv,M2)),("TPhi",mm(T,Phi,M2)),("TinvPhi",mm(Tinv,Phi,M2))):
    for Jn,JJ in (("J(Z0)",J0r),("J(Z0^p)",Jp)):
        X=mm(mm(Psi,JJ,M2),tr(Psi),M2)
        print(nm,"with",Jn,": Psi J Psi^T mod p^2 zero?",all(x==0 for r in X for x in r), X[1][2:],X[2][2:])
