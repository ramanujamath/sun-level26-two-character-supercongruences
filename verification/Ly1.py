# L = (1-t) theta_z - t - t(1+t)/(1+2t) d_x applied to log-solutions on the curve, as power series in t
from fractions import Fraction as Fr
from math import comb
N=14
def H(n): return sum(Fr(1,k) for k in range(1,n+1))
# series in t (exact) of: sum_k sum_ij c * w * x^s t^k, with x=t/(1+2t), and derivatives
# represent functions as power series in t up to N
def ser_mul(a,b):
    r=[Fr(0)]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:N+1-i]): r[i+j]+=x*y
    return r
xs=[Fr(0)]*(N+1)
# x = t/(1+2t) = sum (-2)^{m} t^{m+1}
for m in range(N): xs[m+1]=Fr((-2)**m)
xp=[[Fr(1)]+[Fr(0)]*N]
for s in range(1,2*N+2): xp.append(ser_mul(xp[-1],xs))
def build(weight):
    # returns series for A=sum c w x^s t^k, Az = sum c w k x^s t^k, Ax = sum c w s x^{s-1} t^k
    A=[Fr(0)]*(N+1); Az=[Fr(0)]*(N+1); Ax=[Fr(0)]*(N+1)
    for k in range(N+1):
        for i in range(k+1):
            for j in range(k+1):
                s=i+j; c=comb(k,i)**2*comb(k,j)**2*comb(s,i)*weight(k,i,j)
                if c==0: continue
                tk=[Fr(0)]*(N+1); tk[k]=Fr(1)
                m=ser_mul(xp[s],tk); A=[a+c*b for a,b in zip(A,m)]; Az=[a+c*k*b for a,b in zip(Az,m)]
                if s>0:
                    m2=ser_mul(xp[s-1],tk); Ax=[a+c*s*b for a,b in zip(Ax,m2)]
    return A,Az,Ax
one=[Fr(1)]+[Fr(0)]*N
tser=[Fr(0),Fr(1)]+[Fr(0)]*(N-1)
inv12t=[Fr((-2)**m) for m in range(N+1)]
kap=ser_mul(ser_mul(tser,[Fr(1),Fr(1)]+[Fr(0)]*(N-1)),inv12t)
def L(A,Az,Ax):
    return [a-b-c for a,b,c in zip(ser_mul([Fr(1),Fr(-1)]+[Fr(0)]*(N-1),Az),ser_mul(tser,A),ser_mul(kap,Ax))]
G=build(lambda k,i,j:1)
print("L F:",[str(v) for v in L(*G)][:8])
# eps-log solution: Y1 = log t * G + A_eps, A_eps weights 4H_k-2H_{k-i}-2H_{k-j}
Ae=build(lambda k,i,j:4*H(k)-2*H(k-i)-2*H(k-j))
LY1=[ (1-0)*0 for _ in range(N+1)]
LG_log=ser_mul([Fr(1),Fr(-1)]+[Fr(0)]*(N-1),G[0])   # (1-t) G from theta_z log t
LY1=[a+b for a,b in zip(LG_log,L(*Ae))]
print("L Y1 (z-log):",[str(v) for v in LY1])
# x-log direction: Y = log x * F + A_eta with weights for i->i+eta plus j->j+eta (symmetric): 2*(2H_{k-i}-3H_i+H_s)/2? use i-shift and j-shift sum
Ai=build(lambda k,i,j:(2*H(k-i)-3*H(i)+H(i+j))+(2*H(k-j)-3*H(j)+H(i+j)))
# L(log x * F) = log x * L F - kappa * F / x
xinv_kF=None
LX=L(*Ai)
print("L(A_eta) part:",[str(v) for v in LX])
# L(log x * F) contributes -kappa * F / x ; on curve F/x: x = t/(1+2t) -> F*(1+2t)/t
Fser=G[0]
kF=ser_mul(kap,Fser)               # kappa*F ; divide by x: multiply by (1+2t)/t
kFx=ser_mul(kF,[Fr(1),Fr(2)]+[Fr(0)]*(N-1)); kFx=kFx[1:]+[Fr(0)]
LYx=[a-b for a,b in zip(LX,kFx)]
print("L Y_x:",[str(v) for v in LYx[:N]])
LYx2=[a-2*b for a,b in zip(LX,kFx)]
print("L Y_x (2 log x):",[str(v) for v in LYx2[:N]])
# combination with Y1: try LYx2 + c*LY1
