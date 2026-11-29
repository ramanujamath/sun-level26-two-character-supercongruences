import pickle, sys
from fractions import Fraction as Fr
J0=pickle.load(open('J0.pkl','rb'))
p=int(sys.argv[1]); _,L,_=pickle.load(open(f'row0_{p}.pkl','rb'))
Lam=[[Fr(L.get((i,j),0)) for j in range(4)] for i in range(4)]
def T(A): return [[A[j][i] for j in range(4)] for i in range(4)]
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
def vp(x):
    if x==0: return 99
    n,d=x.numerator,x.denominator; k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
for name,X in (("Lam^T J0 Lam",mm(T(Lam),mm(J0,Lam))),("Lam J0 Lam^T",mm(Lam,mm(J0,T(Lam))))):
    D=[[X[i][j]-p*p*J0[i][j] for j in range(4)] for i in range(4)]
    print(name,"- p^2 J0 : valuations",[[vp(x) for x in r] for r in D])
