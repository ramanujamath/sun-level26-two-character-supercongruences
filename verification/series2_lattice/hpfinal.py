import pickle, sys
from hpsolve import Q, C
from fractions import Fraction as Fr
from hpT0 import coords
bas,pi=pickle.load(open('hpT0.pkl','rb')); G,Bm=pickle.load(open('hpB.pkl','rb'))
basis=pickle.load(open('hp_basis.pkl','rb')); P=330
def toQ(x): return Q(Fr(x.r,1<<P),Fr(x.i,1<<P))
sol=[[toQ(v) for v in b] for b in basis]
Pm=[[sum((bas[i][k]*sol[k][j] for k in range(4)),Q(0)) for j in range(4)] for i in range(4)]
a=[Pm[i][0] for i in range(4)]
def solve2(M,v):
    d=M[0][0]*M[1][1]-M[0][1]*M[1][0]; return [(v[0]*M[1][1]-v[1]*M[0][1])/d,(M[0][0]*v[1]-M[1][0]*v[0])/d]
M=[[a[2].r,a[3].r],[a[2].i,a[3].i]]; alg=[]
for e in ((1,0),(0,1)):
    x=solve2(M,[-(e[0]*a[0].r+e[1]*a[1].r),-(e[0]*a[0].i+e[1]*a[1].i)])
    alg.append([Fr(e[0]),Fr(e[1])]+[Fr(t).limit_denominator(10**8) for t in x])
for n in alg: print("alg cycle",[str(t) for t in n],"residual",abs(sum((a[i]*Q(n[i]) for i in range(4)),Q(0)).c()))
def Bq(u,v): return sum(u[i]*Bm[i][j]*v[j] for i in range(4) for j in range(4))
g1,g2=alg
print("B on Alg:",Bq(g1,g1),Bq(g1,g2),Bq(g2,g2))
def solve4(A,b):
    n=4; Mx=[A[i][:]+[b[i]] for i in range(n)]
    for c in range(n):
        p=max(range(c,n),key=lambda r:abs(Mx[r][c].c())); Mx[c],Mx[p]=Mx[p],Mx[c]
        pv=Mx[c][c]; Mx[c]=[x/pv for x in Mx[c]]
        for r in range(n):
            if r!=c:
                f=Mx[r][c]; Mx[r]=[x-f*y for x,y in zip(Mx[r],Mx[c])]
    return [Mx[i][n] for i in range(n)]
def PD(n):
    rhs=[Q(sum(n[i]*Bm[i][k] for i in range(4))) for k in range(4)]
    return solve4([[Pm[k][j] for j in range(4)] for k in range(4)],rhs)
e1,e2=PD(g1),PD(g2)
print("PD(g1)",[x.c() for x in e1]); print("PD(g2)",[x.c() for x in e2])
X,Zd,A_,B_=map(int,sys.argv[1:5]) if len(sys.argv)>4 else (18,16,1365,181)
Z0=Fr(1,5184)
eta=[Q(B_),Q(A_*Z0),Q(0),Q(0)]
d=e1[2]*e2[3]-e1[3]*e2[2]
x1=(eta[2]*e2[3]-eta[3]*e2[2])/d; x2=(e1[2]*eta[3]-e1[3]*eta[2])/d
print("eta_w = x1 PD(g1)+x2 PD(g2): x1,x2=",x1.c(),x2.c())
print("residual:",[(x1*e1[j]+x2*e2[j]-eta[j]).c() for j in range(4)])
pickle.dump((alg,e1,e2,Pm),open('hpfinal.pkl','wb'))
