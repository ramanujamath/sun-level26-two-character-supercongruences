import numpy as np, sys, pickle, os
from count import count, cmtrace, primes, jac
which=sys.argv[1]
if which=='1': xn,xd,zn,zd,forms,bad=1,11,1,9,((1,78),(2,39),(3,26),(6,13)),{2,3,11,13}
else: xn,xd,zn,zd,forms,bad=1,18,1,16,((1,130),(2,65),(5,26),(10,13)),{2,3,5,13}
fn=f'counts{which}.pkl'
data=pickle.load(open(fn,'rb')) if os.path.exists(fn) else {}
for p in primes(int(sys.argv[2])):
    if p in bad or p in data: continue
    x=xn*pow(xd,-1,p)%p; z=zn*pow(zd,-1,p)%p
    data[p]=(count(p,x,z),cmtrace(p,forms))
pickle.dump(data,open(fn,'wb'))
Ds=[-1,2,-2,3,-3,6,-6,13,-13,26,-26,39,-39,78,-78,5,-5,10,-10,65,-65,130,-130,11,-11,7,-7]
ps=sorted(p for p in data if p>7)
for eps in (1,-1):
    cols=[[p*p for p in ps]] ; names=['p^2']
    cols.append([p for p in ps]); names.append('p'); cols.append([1]*len(ps)); names.append('1')
    for D in Ds:
        cols.append([p*jac(D%p,p) for p in ps]); names.append(f'p({D}/p)')
        cols.append([jac(D%p,p) for p in ps]); names.append(f'({D}/p)')
    A=np.array(cols,dtype=float).T; y=np.array([data[p][0]-eps*data[p][1] for p in ps],dtype=float)
    sol,res,rk,sv=np.linalg.lstsq(A,y,rcond=None)
    resid=np.abs(A@sol-y).max()
    print("eps",eps,"primes",len(ps),"unknowns",A.shape[1],"rank",rk,"max resid",resid)
    if resid<1e-6:
        print({n:round(c,4) for n,c in zip(names,sol) if abs(c)>1e-6})
