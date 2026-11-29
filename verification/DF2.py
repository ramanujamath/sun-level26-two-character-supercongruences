import sys
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); M=p*p; N=p*p
inv=lambda a,m: pow(a%m,-1,m)
x=inv(11,M)
# binomials mod p^2 via exact ints (fine for n<p^2)
def S(n):
    xs=[pow(x,s,M) for s in range(2*n+1)]
    cn=[comb(n,i)%M for i in range(n+1)]
    t=0
    for i in range(n+1):
        ci=cn[i]*cn[i]%M
        if ci==0: continue
        for j in range(n+1):
            cj=cn[j]*cn[j]%M
            if cj: t+=ci*cj*comb(i+j,i)*xs[i+j]
    return t%M
b=[S(n)*pow(121,n,M)%M for n in range(N)]
import pickle; pickle.dump(b,open(f'bfull_{p}.pkl','wb'))
# H truncation mod p
Hh=[Fr(0)]
for k in range(1,2*p): Hh.append(Hh[-1]+Fr(1,k))
h=[]
for n in range(p):
    g=Fr(0)
    for i in range(n+1):
        for j in range(n+1):
            c=comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
            g+=c*Fr(1,11)**(i+j)*(2*Hh[i+j]-3*Hh[i]-3*Hh[j]+2*Hh[n-i]+2*Hh[n-j])
    g=g*121**n/500; h.append(g.numerator*inv(g.denominator,p)%p)
Fp=b[:p]
# D_F = (F - F_p F^sigma)/p mod p, n<N
D=[]
for n in range(N):
    n0,n1=n%p,n//p
    v=(b[n]-Fp[n0]*b[n1])%M
    assert v%p==0; D.append(v//p)
import glob
GG,_,_,_=pickle.load(open(sorted(glob.glob('frobdata_*.pkl'),key=lambda f:int(f[9:-4]))[-1],'rb'))
g1=[q.numerator*inv(q.denominator,p)%p for q in GG[1][:p]]
if 'sub' in sys.argv:
    for n in range(N):
        n0,n1=n%p,n//p
        D[n]=(D[n]-g1[n0]*n1*b[n1])%p
# fit D = F_p(Z) X(Z^p) + H_p(Z) Y(Z^p) [+ thF_p ...]
from math import comb as C2
fx=[]
for n in range(p):
    t=Fr(0)
    for i in range(n+1):
        for j in range(n+1):
            if i+j: t+=C2(n,i)**2*C2(n,j)**2*C2(i+j,i)*(i+j)*Fr(1,11)**(i+j)
    t=t*121**n; fx.append(t.numerator*inv(t.denominator,p)%p)
basis={'Fx':fx,'thFx':[n*c%p for n,c in enumerate(fx)],'F':[c%p for c in Fp],'H':h,'thF':[n*c%p for n,c in enumerate(Fp)],'thH':[n*c%p for n,c in enumerate(h)]}
use=sys.argv[2].split(',')
cols=[];names=[]
for nm in use:
    for m in range(p):
        v=[0]*N
        for n0,c in enumerate(basis[nm]): v[n0+p*m]=c  # note: product u(Z)*Z^{pm}, carries handled: u deg<p so no overlap issues
        cols.append(v);names.append((nm,m))
rows=[[c[n] for c in cols]+[D[n]] for n in range(N)]
m=len(cols);r=0;piv=[]
for c in range(m):
    pv=next((i for i in range(r,N) if rows[i][c]%p),None)
    if pv is None: continue
    rows[r],rows[pv]=rows[pv],rows[r]; iv=inv(rows[r][c],p); rows[r]=[v*iv%p for v in rows[r]]
    for i in range(N):
        if i!=r and rows[i][c]%p:
            f=rows[i][c]; rows[i]=[(a-f*bb)%p for a,bb in zip(rows[i],rows[r])]
    piv.append(c);r+=1
print(p,use,"rank",r,"/",m,"consistent",all(rows[i][m]%p==0 for i in range(r,N)))
sol={}
for i,c in enumerate(piv): sol[names[c]]=rows[i][m]
X=[sol.get(('F',k),0) for k in range(p)]; Y=[sol.get(('H',k),0) for k in range(p)]
print("X",X[:8]); print("Y",Y[:8])
Fw=[c%p for c in b[:p]]
cand={'F':Fw,'thF':[k*c%p for k,c in enumerate(Fw)],'th2F':[k*k*c%p for k,c in enumerate(Fw)],'H':h,'thH':[k*c%p for k,c in enumerate(h)],'G1':g1,'thG1':[k*c%p for k,c in enumerate(g1)]}
def fitc(target,keys):
    rows2=[[cand[k][n] for k in keys]+[target[n]] for n in range(p)]
    mm=len(keys);r=0;pv2=[]
    for c in range(mm):
        pv=next((i for i in range(r,p) if rows2[i][c]%p),None)
        if pv is None: continue
        rows2[r],rows2[pv]=rows2[pv],rows2[r]; iv=inv(rows2[r][c],p); rows2[r]=[v*iv%p for v in rows2[r]]
        for i in range(p):
            if i!=r and rows2[i][c]%p:
                f=rows2[i][c]; rows2[i]=[(a-f*bb)%p for a,bb in zip(rows2[i],rows2[r])]
        pv2.append(c);r+=1
    ok=all(rows2[i][mm]%p==0 for i in range(r,p))
    return ok,{keys[c]:rows2[i][mm] for i,c in enumerate(pv2)} if ok else None
for nm,T in (("X",X),("Y",Y)):
    for keys in (['F'],['F','thF'],['F','H'],['F','thF','H'],['F','thF','H','G1'],['F','thF','th2F','H','thH','G1','thG1']):
        ok,c=fitc(T,keys)
        if ok: print(nm,"in span",keys,c); break
    else: print(nm,"not in small spans")
def qq(l): return ((pow(l,p-1,p*p)-1)//p)%p
print("q_p(11)",qq(11),"q2",qq(2),"q3",qq(3),"q5",qq(5))
