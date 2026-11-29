import sys, numpy as np, os
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); NZ=int(sys.argv[2]); KMAX=int(sys.argv[3]); E=KMAX+3; MOD=p**E
SH=p**KMAX; NT=NZ+SH+1; SX=2*NT+1
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'tails_common.py')).read())
Fc=np.zeros((NT,SX),dtype=object)
for n in range(NT):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j; Fc[n,s]=(Fc[n,s]+comb(n,i)**2*comb(n,j)**2*comb(s,i))%MOD
def T(m):
    r=np.zeros((NZ,SX),dtype=object); r[:]=Fc[m:m+NZ]; return r
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def Tx(m):
    r=np.zeros((NZ,SX),dtype=object)
    for n in range(NZ):
        for i in range(n+1):
            for j in range(n+1):
                v=C(n,i+m)**2*C(n,j+m)**2*C(i+j+2*m,i+m)
                if v: r[n,i+j]=(r[n,i+j]+v)%MOD
    return r
F=T(0)
for name,TT in (("z-tails",T),("x-tails",Tx)):
    for k in range(0,KMAX+1):
        G=TT(p**k)
        wz=(mul(thz(G),F)-mul(G,thz(F)))%MOD   # = F^2 G/F * theta_z log(G/F) ; units, so valuation same
        wx=(mul(thx(G),F)-mul(G,thx(F)))%MOD
        print(name,"k=%d: v(theta_z log(G_k/F))=%d  v(theta_x log(G_k/F))=%d  (claim >= %d)"%(k,val(wz),val(wx),k))
