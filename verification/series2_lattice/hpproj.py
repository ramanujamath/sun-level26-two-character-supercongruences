import pickle
from hpsolve import Q, C
from fractions import Fraction as Fr
import numpy as np
alg,e1,e2,Pm=pickle.load(open('hpfinal.pkl','rb')); G_,Bm=pickle.load(open('hpB.pkl','rb'))
B=np.array([[float(x) for x in r] for r in Bm]); P=np.array([[x.c() for x in r] for r in Pm])
g=np.array([[float(x) for x in n] for n in alg]); E=np.array([[x.c() for x in e] for e in (e1,e2)])
Z0=1/5184; A_,B_=1365,181
v=B_*P[:,0]+A_*Z0*P[:,1]            # int_{b_k} eta_w
gam=np.linalg.solve(B.T,v)           # gam_i B[i][k] = v_k
Gr=g@B@g.T; coef=np.linalg.solve(Gr, g@B@gam)
eta_alg=coef@E
print("coefficients of projection onto Alg:",coef)
print("eta_alg (d-frame coords):",eta_alg)
print("omega-coordinate of eta_alg (prediction for c1+c2=B=1):",eta_alg[0])
# isotypic lines: s with PD(g1)+s PD(g2) of constant phase
def phase_defect(s):
    w=E[0]+s*E[1]; return np.imag(w[0]*np.conj(w[1]))
for s0 in np.linspace(-5,5,2001):
    pass
ss=np.linspace(-10,10,200001); vals=[phase_defect(s) for s in ss]
roots=[ (ss[i]+ss[i+1])/2 for i in range(len(ss)-1) if vals[i]*vals[i+1]<0]
print("candidate s:",roots)
for s in roots:
    w=E[0]+s*E[1]; print(" s=",s," ratios:",w/w[0]," B(gamma,gamma)=",(g[0]+s*g[1])@B@(g[0]+s*g[1]))
print("---- exact lines")
ga=g[0]+1.2*g[1]
# orthogonal complement in Alg
x=np.array([1.0,0.0]); 
# gb = g1 + t g2 with B(ga,gb)=0
t=-(ga@B@g[0])/(ga@B@g[1]); gb=g[0]+t*g[1]
print("t for orthogonal line:",t)
for nm,gg,ss in (("a",ga,1.2),("b",gb,t)):
    w=E[0]+ss*E[1]; print(nm,"PD ratios",w/w[0],"phase",np.angle(w), "B=",gg@B@gg)
# decompose eta_alg = ua*PD(ga)+ub*PD(gb)
Wa=E[0]+1.2*E[1]; Wb=E[0]+t*E[1]
M=np.array([Wa[:2],Wb[:2]]).T; u=np.linalg.solve(M,eta_alg[:2])
print("u:",u," c_a=",u[0]*Wa[0]," c_b=",u[1]*Wb[0], " check comps 2,3:",u[0]*Wa[2:]+u[1]*Wb[2:]-eta_alg[2:])
print("35/26=",35/26," -9/26=",-9/26)
