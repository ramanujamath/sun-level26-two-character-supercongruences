import pickle
from hpsolve import Q, C
from fractions import Fraction as Fr
from decimal import Decimal as D, getcontext
getcontext().prec=110
dp,Pm,B,alg=pickle.load(open('hpalg.pkl','rb'))
def piD():
    def at(x):
        x=D(x); s=D(0); t=1/x; k=0; x2=x*x
        while abs(t)>D(10)**-108: s+=(t/(2*k+1))*(1 if k%2==0 else -1); t/=x2; k+=1
        return s
    return 16*at(5)-4*at(239)
pi=Fr(piD()); tpi=Q(0,2*pi)
T0=[[Q(1),Q(0),Q(0),Q(0)],[tpi,Q(1),Q(0),Q(0)],[tpi*tpi*Q(Fr(1,2)),tpi,Q(1),Q(0)],[Q(0),Q(0),Q(0),Q(1)]]
def vm(v,M): return [sum((v[k]*M[k][j] for k in range(4)),Q(0)) for j in range(4)]
def coords(vs,v):  # express v in basis vs (4 vectors) solving linear system
    n=4; M=[[vs[j][i] for j in range(n)]+[v[i]] for i in range(n)]
    for c in range(n):
        p=max(range(c,n),key=lambda r:abs(M[r][c].c())); M[c],M[p]=M[p],M[c]
        pv=M[c][c]; M[c]=[x/pv for x in M[c]]
        for r in range(n):
            if r!=c:
                f=M[r][c]; M[r]=[x-f*y for x,y in zip(M[r],M[c])]
    return [M[i][n] for i in range(n)]
b4=vm(dp[0],T0)
bas=[dp[0],dp[1],dp[2],b4]
print("delta'_4 in basis (d1,d2,d3,d1T0):",[x.c() for x in coords(bas,dp[3])])
for nm,v in (("d2 T0",vm(dp[1],T0)),("d3 T0",vm(dp[2],T0)),("d1 T0^2",vm(b4,T0))):
    print(nm,[x.c() for x in coords(bas,v)])
pickle.dump((bas,pi),open('hpT0.pkl','wb'))
