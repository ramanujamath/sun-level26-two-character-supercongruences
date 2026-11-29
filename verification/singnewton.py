import numpy as np
from fractions import Fraction as Fr
from hw2 import g_poly
g=g_poly(Fr(1,11)); Q=[(np.array(q),float(c)) for q,c in g.items()]
def G(X):
    u,v,w,z=X; t=np.array([u,v,w])
    vals=[sum(c*np.prod(t**q) for q,c in Q)]
    for i in range(3): vals.append(sum(c*q[i]*np.prod(t**q) for q,c in Q))
    gv=vals[0]
    return np.array([1-z*gv, z*vals[1], z*vals[2], z*vals[3]])
def J(X,h=1e-7):
    f0=G(X); M=np.zeros((4,4),complex)
    for k in range(4):
        d=np.zeros(4,complex); d[k]=h; M[:,k]=(G(X+d)-f0)/h
    return M
rng=np.random.default_rng(1); zs=[]
for trial in range(400):
    X=rng.normal(size=4)+1j*rng.normal(size=4)
    try:
        for it in range(60):
            X=X-np.linalg.solve(J(X),G(X))
        if np.abs(G(X)).max()<1e-10 and min(abs(X[:3]))>1e-6: zs.append(X[3])
    except Exception: pass
roots=np.roots([656100,-7400380,13452901,-10160854,1771561])
uz=[]
for z in zs:
    if all(abs(z-y)>1e-6 for y in uz): uz.append(z)
print("singular-fibre z values found:",np.round(uz,8))
print("roots of Delta:",np.round(roots,8))
