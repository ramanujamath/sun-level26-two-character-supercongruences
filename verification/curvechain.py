# Theorem thm:curveC, Steps 1-3: R_0 = T_0 and R_1 = phi_1 mod p^2 (curve_r0.py), and the congruences (i), (ii), (*).
# Usage: python3 curvechain.py p N
# Verify the steps of the proof of (C): (i) A_p = (1+2t^p)(B_p - u T0) mod p, (ii) A_p = T0 (Delta/p)/(theta L)^sigma mod p,
# and (*) y = T0 [y^sigma + Delta (theta y)^sigma/(theta L)^sigma] mod p^2, on the level-26 curve.
import sys,runpy,io,contextlib,os
pp,NN=sys.argv[1],sys.argv[2]
sys.argv=['curve_r0.py',pp,NN]
with contextlib.redirect_stdout(io.StringIO()): G=runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)),'curve_r0.py'))
p=G['p'];N=G['N'];mul=G['mul'];inv=G['inv'];P=G['P'];T0=G['T0'];Ap=G['Ap'];Bp=G['Bp'];delta=G['delta'];at_tp=G['at_tp'];th=G['G']['th']
Zi=G['G']['Zi'];G2=G['G']['G'];thlog=None
p2=p*p
L0=N-p-5
# q = X^{-1}(t): use log-free h from Frobenius method: theta L = 1 + theta(h), h = W1/Z / p^S
H1=G2['W1']; pS=G2['pS']; iZ=inv(Zi)
hS=mul(H1,iZ)            # p^S h
thLS=[(x)%P for x in th(hS)]; thLS[0]=(thLS[0]+pS)%P   # p^S theta L
assert all(x%pS==0 for x in thLS); thL=[(x//pS)%P for x in thLS]
# Delta = p h - h^sigma  (scaled)
DS=[(p*a-b)%P for a,b in zip(hS,at_tp(hS))]
assert all(x%pS==0 for x in DS); Dl=[(x//pS)%P for x in DS]
assert all(x%p==0 for x in Dl[:L0])
u=[(x//p) for x in delta]; Dp=[(x//p) for x in Dl]
y=mul(Zi,[1,2]+[0]*(N-2))
s2=[0]*N; s2[0]=1; s2[p]=2
i1=[(a-b)%p for a,b in zip(Ap, mul(s2,[(x-z)%P for x,z in zip(Bp,mul(u,T0))]))]
ithL=inv(at_tp(thL))
i2=[(a-b)%p for a,b in zip(Ap, mul(mul(T0,Dp),ithL))]
ys=at_tp(y); thys=at_tp(th(y))
rhs=mul(T0,[(a+b)%P for a,b in zip(ys,mul(mul(Dl,thys),ithL))])
st=[(a-b)%p2 for a,b in zip(y,rhs)]
print(p,"(i) ok:",not any(i1[:L0])," (ii) ok:",not any(i2[:L0])," (*) ok:",not any(st[:L0]))
