import sys, numpy as np
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); NZ=int(sys.argv[2]); KMAX=int(sys.argv[3]); E=KMAX+4; MOD=p**E
SX=2*NZ+1
def C(a,b): return comb(a,b) if 0<=b<=a else 0
def Tx(m):  # coefficients c(n,i+m,j+m) at x^{i+j} z^n
    r=np.zeros((NZ,SX),dtype=object)
    for n in range(NZ):
        for i in range(n+1):
            for j in range(n+1):
                v=C(n,i+m)**2*C(n,j+m)**2*C(i+j+2*m,i+m)
                if v: r[n,i+j]=(r[n,i+j]+v)%MOD
    return r
import os; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'tails_common.py')).read())
F=Tx(0)
D0=(F-ell(F,0,0))%MOD
print("p",p,"v(D0) =",val(D0))
Gprev=Tx(1)
for k in range(1,KMAX+1):
    Gk=Tx(p**k)
    Dk=(Gk-ell(Gprev,0,2*p**(k-1)))%MOD
    X=(mul(Dk,sig(F))-mul(D0,sig(Gprev)))%MOD
    print(" k=%d: v(D^x_k)=%d, v(D^x_k F^s - D0 G^x_{k-1}^s)=%d   (want >= %d)"%(k,val(Dk),val(X),k+1))
    Gprev=Gk
