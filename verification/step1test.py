import pickle
from fractions import Fraction as Fr
from regframe import pmul, psub, pdivmod, trim, a
Q,b=pickle.load(open('regframe.pkl','rb'))
p,v,LZ,C,F=pickle.load(open('contrib_7.pkl','rb'))
def vp(x):
    if x==0: return 99
    n,d=x.numerator,x.denominator; k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
print("v_7 of b0 coeffs:",[vp(c) for c in b[0]],"  Q coeffs:",[vp(c) for c in Q])
# regularity check: for i=0,1,2: P_i = (c_i - c3 b_i)*a4 must be divisible by Q^2 * Z ... check numerically at the roots instead:
# c3 = b2 - a3/a4 ; c2 = th b2 + b1 - a2/a4 ; c1 = th b1 + b0 - a1/a4 ; c0 = th b0 - a0/a4
th=lambda P: [i*c for i,c in enumerate(P)]
a4=a[4]
num3=psub(pmul(b[2],a4),a[3])                          # c3*a4
num2=psub(pmul(psub(trim([x+y for x,y in zip(th(b[2])+[0]*9,b[1]+[0]*9)][:9]),[0]),a4),a[2])
def comb_add(x,y):
    n=max(len(x),len(y)); return trim([(x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0) for i in range(n)])
c2a4=psub(pmul(comb_add(th(b[2]),b[1]),a4),a[2])
c1a4=psub(pmul(comb_add(th(b[1]),b[0]),a4),a[1])
c0a4=psub(pmul(th(b[0]),a4),a[0])
# (c_i - c3 b_i)*a4 = c_i a4 - c3a4 * b_i
P2=psub(c2a4,pmul(num3,b[2])); P1=psub(c1a4,pmul(num3,b[1])); P0=psub(c0a4,pmul(num3,b[0]))
Qt=pmul([Fr(0),Fr(1)],Q)
for name,P in (('P2',P2),('P1',P1),('P0',P0)):
    _,r=pdivmod(P,pmul(Q,Qt))
    print(name,"divisible by Q*ZQ:",not any(r))
