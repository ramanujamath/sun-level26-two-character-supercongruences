import pickle
from hpsolve import Q, C
from fractions import Fraction as Fr
ds,lam=pickle.load(open('hpQ.pkl','rb'))
_,c=pickle.load(open('hpcart.pkl','rb'))
basis=pickle.load(open('hp_basis.pkl','rb')); P=330
def toQ(x): return Q(Fr(x.r,1<<P),Fr(x.i,1<<P))
bas=[[toQ(v) for v in b] for b in basis]        # bas[k][j]: d^j/dZ^j of solution k at Z0
dp=[[x*lam[i] for x in ds[i]] for i in range(4)] # delta'_i coefficient rows
Pm=[[sum((dp[i][k]*bas[k][j] for k in range(4)),Q(0)) for j in range(4)] for i in range(4)]
cp=[[c[i][j]*lam[j]/lam[i] for j in range(4)] for i in range(4)]
def rat(q,den=10**6):
    r=Fr(q.r).limit_denominator(den); assert abs(float(q.r-r))<1e-40 and abs(float(q.i))<1e-40,(q.c()); return r
cpr=[[rat(cp[i][j]) for j in range(4)] for i in range(4)]
Bd=[Fr(-2)]+[Fr(-2)/cpr[j][0]*cpr[0][j] for j in (1,2,3)]
B=[[ -cpr[i][j]*Bd[i]/2 for j in range(4)] for i in range(4)]
print("B (intersection form on delta'):"); [print([str(x) for x in r]) for r in B]
print("symmetric:",all(B[i][j]==B[j][i] for i in range(4) for j in range(4)))
# Alg_Q: n with sum n_i Pm[i][0] = 0. Solve n3,n4 from n1,n2 (real 2x2 system per unit vector)
a=[Pm[i][0] for i in range(4)]
import itertools
def solve2(M,v):  # 2x2 real Fractions
    d=M[0][0]*M[1][1]-M[0][1]*M[1][0]
    return [(v[0]*M[1][1]-v[1]*M[0][1])/d,(M[0][0]*v[1]-M[1][0]*v[0])/d]
M=[[a[2].r,a[3].r],[a[2].i,a[3].i]]
alg=[]
for e in ((1,0),(0,1)):
    rhs=[-(e[0]*a[0].r+e[1]*a[1].r),-(e[0]*a[0].i+e[1]*a[1].i)]
    x=solve2(M,rhs); print("n3,n4 for",e,":",[float(t) for t in x],[Fr(t).limit_denominator(10**6) for t in x])
    alg.append([Fr(e[0]),Fr(e[1])]+[Fr(t).limit_denominator(10**6) for t in x])
for n in alg:
    res=sum((a[i]*Q(n[i]) for i in range(4)),Q(0)); print("residual",res.c())
pickle.dump((dp,Pm,B,alg),open('hpalg.pkl','wb'))
