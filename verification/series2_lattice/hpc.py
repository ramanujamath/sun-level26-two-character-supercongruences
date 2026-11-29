import pickle
from hpsolve import Q, C
from fractions import Fraction as Fr
from decimal import Decimal as D, getcontext
getcontext().prec=60
alg,e1,e2,Pm=pickle.load(open('hpfinal.pkl','rb')); G_,Bm=pickle.load(open('hpB.pkl','rb'))
g1,g2=alg
def Bq(u,v): return sum(u[i]*Bm[i][j]*v[j] for i in range(4) for j in range(4))
s=Fr(8,5); ga=[a+s*b for a,b in zip(g1,g2)]
t=-Bq(ga,g1)/Bq(ga,g2); gb=[a+t*b for a,b in zip(g1,g2)]
print("t=",t,"B(ga)=",Bq(ga,ga),"B(gb)=",Bq(gb,gb))
Wa=[x+Q(s)*y for x,y in zip(e1,e2)]; Wb=[x+Q(t)*y for x,y in zip(e1,e2)]
Z0=Fr(1,5184); eta=[Q(181),Q(1365*Z0)]
d=Wa[0]*Wb[1]-Wa[1]*Wb[0]
ua=(eta[0]*Wb[1]-eta[1]*Wb[0])/d; ub=(Wa[0]*eta[1]-Wa[1]*eta[0])/d
ca=ua*Wa[0]; cb=ub*Wb[0]
print("phase check a:",[ (x/Wa[0]).c() for x in Wa])
print("phase check b:",[ (x/Wb[0]).c() for x in Wb])
def dec(f): return D(f.numerator)/D(f.denominator)
print("c_a =",dec(ca.r),"imag",float(ca.i)); print("c_b =",dec(cb.r))
pickle.dump((ca,cb,Wa,Wb),open('hpc.pkl','wb'))
