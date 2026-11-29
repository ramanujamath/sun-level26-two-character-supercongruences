import pickle
from fractions import Fraction as Fr
from collections import defaultdict
from upoly import factorint
unk,ker,unk2,ker2=pickle.load(open('pfexact.pkl','rb'))
def ops(U,v):
    d=defaultdict(lambda: defaultdict(Fr))
    for (a,b,k,l),c in zip(U,v):
        if c: d[(a,b)][(k,l)]+=c
    return d
P1=ops(unk,ker[0]); P2=ops(unk2,ker2[0])
def pmul(A,B):
    r=defaultdict(Fr)
    for (a,b),c in A.items():
        for (e,f),g in B.items(): r[(a+e,b+f)]+=c*g
    return r
def psub(A,B):
    r=defaultdict(Fr,A)
    for k,v in B.items(): r[k]-=v
    return {k:v for k,v in r.items() if v}
# delta = det [[P1_{zx}, P1_{xx}],[P2_{zx}, P2_{xx}]]  (keys (a,b)=(theta_z power, theta_x power); (1,1)=zx,(0,2)=xx)
delta=psub(pmul(P1[(1,1)],P2[(0,2)]),pmul(P1[(0,2)],P2[(1,1)]))
from math import lcm
L=1
for v in delta.values(): L=lcm(L,v.denominator)
D={k:int(v*L) for k,v in delta.items()}
print("delta (x^k z^l: coeff), scaled:",sorted(D.items()))
def ev(x,z): return sum(Fr(c)*x**k*z**l for (k,l),c in D.items())
print("delta(0,0) =",ev(Fr(0),Fr(0)), factorint(ev(Fr(0),Fr(0))))
for (x,z) in [(Fr(1,11),Fr(1,9)),(Fr(1,18),Fr(1,16))]:
    v=ev(x,z); print("P0",(x,z),"delta =",v,"num",factorint(v.numerator),"den",factorint(v.denominator))
pickle.dump(D,open('delta.pkl','wb'))
