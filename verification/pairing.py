import pickle
from fractions import Fraction as Fr
from math import comb
coef=pickle.load(open('exactA.pkl','rb'))
G,h,F,lam=pickle.load(open('frobdata_110.pkl','rb'))
N=40
def th(a,k=1): return [Fr(n)**k*v for n,v in enumerate(a[:N])]
def add(a,b_): return [x+y for x,y in zip(a,b_)]
def scal(c,a): return [c*x for x in a]
def mul(a,b_):
    r=[Fr(0)]*N
    for i,x in enumerate(a[:N]):
        if x:
            for j in range(N-i): r[i+j]+=x*b_[j]
    return r
U=[[None]*4 for _ in range(4)]
for i in range(4):
    for j in range(3):
        s=[Fr(0)]*N
        for k in range(min(i,j)+1): s=add(s,scal(comb(i,k),th(G[j-k],i-k)))
        U[i][j]=s
    U[i][3]=th(h,i)
A=[[None]*4 for _ in range(4)]
for i in range(4):
    for j in range(4):
        a,b_=min(i,j),max(i,j)
        poly=[coef.get((a,b_,e),Fr(0)) for e in range(15)]
        if i!=j: poly=[c/2 for c in poly]
        A[i][j]=poly+[Fr(0)]*(N-15)
J=[[None]*4 for _ in range(4)]
for s in range(4):
    for t in range(4):
        tot=[Fr(0)]*N
        for i in range(4):
            for j in range(4):
                tot=add(tot,mul(mul(U[i][s],A[i][j]),U[j][t]))
        J[s][t]=tot
print("J0 constant? max index of nonzero non-constant coeff:",max((n for s in range(4) for t in range(4) for n in range(1,N) if J[s][t][n]!=0),default=None))

def val(a): return next((n for n,x in enumerate(a) if x!=0),None)
ref=None
for s_ in range(4):
    for t in range(4):
        v=val(J[s_][t])
        if v is not None and (ref is None or v<ref[2]): ref=(s_,t,v)
s0,t0,v0=ref
print("reference entry",(s0,t0),"valuation",v0)
def div(a,b_):
    va=val(a)
    if va is None: return Fr(0),True
    vb=val(b_)
    a2=a[vb:]; b2=b_[vb:]
    q=[Fr(0)]*(N-vb); 
    for k in range(N-vb):
        q[k]=(a2[k]-sum(q[i]*b2[k-i] for i in range(k)))/b2[0]
    const=all(x==0 for x in q[1:N-vb-12])
    return q[0],const
J0=[[None]*4 for _ in range(4)]; allc=True
for s_ in range(4):
    for t in range(4):
        c_,ok=div(J[s_][t],J[s0][t0]); J0[s_][t]=c_; allc&=ok
print("ratios constant:",allc)
print("J0 =",[[str(x) for x in r] for r in J0])
pickle.dump(J0,open('J0.pkl','wb'))
