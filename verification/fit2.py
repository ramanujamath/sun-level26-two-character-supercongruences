import numpy as np, sys, pickle, os, itertools
from count2 import count
from count import cmtrace
from trunc import primes, jac
which=sys.argv[1]; PMAX=int(sys.argv[2])
if which=='1': xn,xd,zn,zd,forms,bad,gens=1,11,1,9,((1,78),(2,39),(3,26),(6,13)),{2,3,11,13},(-1,2,3,13)
else: xn,xd,zn,zd,forms,bad,gens=1,18,1,16,((1,130),(2,65),(5,26),(10,13)),{2,3,5,13},(-1,2,3,5,13)
fn=f'counts{which}.pkl'
data=pickle.load(open(fn,'rb')) if os.path.exists(fn) else {}
for p in primes(PMAX):
    if p in bad or p in data: continue
    x=xn*pow(xd,-1,p)%p; z=zn*pow(zd,-1,p)%p
    data[p]=(count(p,x,z),cmtrace(p,forms))
pickle.dump(data,open(fn,'wb'))
Ds=[]
for e in itertools.product((0,1),repeat=len(gens)):
    d=1
    for g,k in zip(gens,e): d*=g**k
    Ds.append(d)
ps=sorted(p for p in data if p>13)
for eps in (1,-1):
    cols=[[p*p for p in ps]]; names=['p^2']
    for D in Ds:
        cols.append([p*jac(D%p,p) for p in ps]); names.append(f'p({D}/p)')
        cols.append([jac(D%p,p) for p in ps]); names.append(f'({D}/p)')
    A=np.array(cols,dtype=float).T; y=np.array([data[p][0]-eps*data[p][1] for p in ps],dtype=float)
    sol,res,rk,sv=np.linalg.lstsq(A,y,rcond=None)
    print("eps",eps,"primes",len(ps),"unknowns",A.shape[1],"rank",rk,"max resid",np.abs(A@sol-y).max())
    if np.abs(A@sol-y).max()<1e-6: print({n:round(c,3) for n,c in zip(names,sol) if abs(c)>1e-6})
