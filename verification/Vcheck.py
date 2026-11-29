from fractions import Fraction as Fr
from math import comb
def ser_mul(a,b,N):
    r=[Fr(0)]*(N+1)
    for i,x in enumerate(a[:N+1]):
        if x:
            for j,y in enumerate(b[:N+1-i]): r[i+j]+=x*y
    return r
def ser_inv(a,N):
    r=[Fr(0)]*(N+1); r[0]=1/a[0]
    for n in range(1,N+1): r[n]=-sum(a[k]*r[n-k] for k in range(1,n+1) if k<len(a))/a[0]
    return r
N=8
X=[Fr(0),Fr(1)]+[Fr(0)]*(N-1)
T=ser_mul(X,ser_inv([Fr(1),Fr(-2)]+[Fr(0)]*(N-1),N),N)
Tp=[[Fr(1)]+[Fr(0)]*N]
for k in range(1,N+2): Tp.append(ser_mul(Tp[-1],T,N))
G=[Fr(0)]*(N+1)
for k in range(N+1):
    for i in range(k+1):
        for j in range(k+1):
            s=i+j
            if s>N: continue
            c=comb(k,i)**2*comb(k,j)**2*comb(s,i)
            xs=[Fr(0)]*(N+1); xs[s]=Fr(1)
            G=[g+c*v for g,v in zip(G,ser_mul(xs,Tp[k],N))]
sq=[Fr(0)]*(N+1)
for m in range(N+1): sq=[a+comb(2*m,m)*(-1)**m*b for a,b in zip(sq,Tp[m])]
one=[Fr(1)]+[Fr(0)]*N
m12=[Fr(1),Fr(-2)]+[Fr(0)]*(N-1)
onemT=[a-b for a,b in zip(one,T)]
numQ=[a-b for a,b in zip(ser_mul(ser_mul(onemT,m12,N),G,N),sq)]
onepT=[a+b for a,b in zip(one,T)]
numP=[a-b for a,b in zip(sq,ser_mul(ser_mul(onepT,m12,N),G,N))]
den=ser_mul(T,m12,N)   # starts at X^1
def div(num):
    assert num[0]==0
    return ser_mul(num[1:]+[Fr(0)],ser_inv(den[1:]+[Fr(0)],N),N)
VQ=div(numQ); VP=div(numP)
for p,dQ,dP in ((5,[0,0,2,3,4,4],[3,3,3,1,0,4]),(7,[0,0,5,6,2,1],[5,5,6,4,4,2])):
    r=lambda v:(v.numerator*pow(v.denominator,-1,p))%p
    print(p,"predicted VQ",[r(v) for v in VQ[:len(dQ)]],"observed",dQ)
    print(p,"predicted VP",[r(v) for v in VP[:len(dP)]],"observed",dP)
