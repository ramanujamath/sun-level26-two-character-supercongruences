import pickle, sys
from fractions import Fraction as Fr
from regframe import pmul, psub, pdivmod, trim, a
p=int(sys.argv[1])
_,LamF,row0=pickle.load(open(f'row0_{p}.pkl','rb'))
Q,b=pickle.load(open('regframe.pkl','rb'))
M2=p*p
def m2(x): x=Fr(x); return x.numerator*pow(x.denominator,-1,M2)%M2
def ev(poly,z): return sum(Fr(c)*z**i for i,c in enumerate(poly))
th=lambda P: [i*c for i,c in enumerate(P)]
def addp(x,y):
    n=max(len(x),len(y)); return trim([(x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0) for i in range(n)])
ZQ=[Fr(0)]+Q
a4=a[4]
c3a4=psub(pmul(b[2],a4),a[3])
P=[psub(psub(pmul(th(b[0]),a4),a[0]),pmul(c3a4,b[0])),
   psub(psub(pmul(addp(th(b[1]),b[0]),a4),a[1]),pmul(c3a4,b[1])),
   psub(psub(pmul(addp(th(b[2]),b[1]),a4),a[2]),pmul(c3a4,b[2]))]
num33=psub(pmul(c3a4,ZQ),pmul(th(ZQ),a4))
def Mprime(z):
    z=Fr(z)
    A4=ev(a4,z); zq=ev(ZQ,z)
    r3=[ev(P[i],z)/(A4*zq) for i in range(3)]+[ev(num33,z)/(A4*zq)]
    return [[0,1,0,0],[0,0,1,0],[-ev(b[0],z),-ev(b[1],z),-ev(b[2],z),zq],r3]
Z0=Fr(1,5184)
# work mod p^2 with integers: Z0 -> residue
z0=m2(Z0); z0p=pow(z0,p,M2)
def Mmod(zres):
    # evaluate rational functions at a residue mod p^2: use exact rational evaluation at the integer representative
    return [[m2(x) for x in row] for row in Mprime(Fr(zres))]
K=Mmod(z0p)          # M'(Z0^p)
M0=Mmod(z0)          # M'(Z0)
def polyval(c,zres,k=0):  # theta^k of polynomial (coeff list mod p^2) at zres
    return sum((n**k)*x*pow(zres,n,M2) for n,x in enumerate(c))%M2
# rows of Phi'(Z0) mod p^2: row_i = theta^i row0 + i p theta^{i-1} row0 K  (i<=2); row3 from theta e2 relation
def vecmat(v,Mx): return [sum(v[k]*Mx[k][j] for k in range(4))%M2 for j in range(4)]
R=[[polyval(row0[j],z0,k) for j in range(4)] for k in range(4)]   # theta^k row0 at Z0
row1=[(R[1][j]+p*vecmat(R[0],K)[j])%M2 for j in range(4)]
tmp=vecmat(R[1],K)
row2=[(R[2][j]+2*p*tmp[j])%M2 for j in range(4)]
# theta row2 at Z0 ≈ R[3] + 2p theta(R1)K... : theta(row2) = theta^3 row0 + 2p theta^2 row0 K  (mod p^2)
th_row2=[(R[3][j]+2*p*vecmat(R[2],K)[j])%M2 for j in range(4)]
bz=[m2(ev(b[i],Z0)) for i in range(3)]; zq=m2(ev(ZQ,Z0))
p_row2K=[p*x%M2 for x in vecmat(row2,K)]
row3=[((th_row2[j]+p_row2K[j]+bz[0]*R[0][j]+bz[1]*row1[j]+bz[2]*row2[j])*pow(zq,-1,M2))%M2 for j in range(4)]
Phi=[R[0][:],row1,row2,row3]
Dp=(pow(z0,p-1,M2)-1)%M2
T=[[((1 if i==j else 0)+Dp*M0[i][j])%M2 for j in range(4)] for i in range(4)]
Tinv=[[((1 if i==j else 0)-Dp*M0[i][j])%M2 for j in range(4)] for i in range(4)]
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(4))%M2 for j in range(4)] for i in range(4)]
def charpoly(A):
    # Faddeev-LeVerrier needs division by k<=4 (fine, p>4)
    n=4; Mk=[[0]*4 for _ in range(4)]; c=[1]; I=[[1 if i==j else 0 for j in range(4)] for i in range(4)]
    Ak=[[0]*4 for _ in range(4)]; coeffs=[1]
    Mk=I; 
    for k in range(1,n+1):
        AM=mm(A,Mk); ck=(-pow(k,-1,M2)*sum(AM[i][i] for i in range(4)))%M2
        coeffs.append(ck)
        Mk=[[ (AM[i][j]+(ck if i==j else 0))%M2 for j in range(4)] for i in range(4)]
    return coeffs   # X^4 + c1 X^3 + ...
sym=lambda x: x if x<=M2//2 else x-M2
for name,Psi in (("Phi*T",mm(Phi,T)),("Phi*T^-1",mm(Phi,Tinv)),("Phi",Phi)):
    print(name,"charpoly coeffs (X^4,X^3,X^2,X,1) mod p^2:",[sym(c) for c in charpoly(Psi)])
pickle.dump((Phi,T,Tinv),open(f'cmPhi_{p}.pkl','wb'))
