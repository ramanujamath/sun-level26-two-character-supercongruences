import pickle, sys, itertools
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); DZ=int(sys.argv[2]); mu_sign=int(sys.argv[3])
N0=int(sys.argv[4])
G,h,F,lam=pickle.load(open(f'frobdata_{N0}.pkl','rb'))
N=len(h)
def th(a,k=1): return [Fr(n)**k*v for n,v in enumerate(a)]
def add(a,b): return [x+y for x,y in zip(a,b)]
def scal(c,a): return [c*x for x in a]
def mul(a,b,L):
    r=[Fr(0)]*L
    for i,x in enumerate(a[:L]):
        if x:
            for j in range(min(len(b),L-i)): r[i+j]+=x*b[j]
    return r
Z=[[None]*4 for _ in range(4)]
cols=[G[0],G[1],G[2]]
for i in range(4):
    for j in range(3):
        s=[Fr(0)]*N
        for k in range(min(i,j)+1): s=add(s,scal(comb(i,k),th(cols[j-k],i-k)))
        Z[i][j]=s
    Z[i][3]=th(h,i)
U=Z
L=N
def det(M,L):
    n=len(M)
    if n==1: return M[0][0][:L]
    tot=[Fr(0)]*L
    for c in range(n):
        minor=[row[:c]+row[c+1:] for row in M[1:]]
        d=mul(M[0][c],det(minor,L),L)
        tot=add(tot,scal((-1)**c,d))
    return tot
D=det(U,L)
v=next(i for i,x in enumerate(D) if x!=0)
print("det U = Z^%d * unit, leading coeff"%v, D[v])
# adjugate
adj=[[None]*4 for _ in range(4)]
for i in range(4):
    for j in range(4):
        minor=[[U[r][c] for c in range(4) if c!=i] for r in range(4) if r!=j]
        adj[i][j]=scal((-1)**(i+j),det(minor,L))
u=D[v:]+[Fr(0)]*v
def sinv(a,L):
    r=[Fr(0)]*L; r[0]=1/a[0]
    for k in range(1,L): r[k]=-sum(a[i]*r[k-i] for i in range(1,k+1))/a[0]
    return r
ui=sinv(u,L)
# U(W)^{-1} = W^{-v} * adj(W) * ui(W)
Uinv=[[mul(adj[i][j],ui,L) for j in range(4)] for i in range(4)]
Lam=[Fr(1),Fr(p),Fr(p*p),Fr(mu_sign*p)]
# Phi(Z) = U(Z) Lam Uinv(Z^p) Z^{-p v}; compute Z^{p v} Phi as power series up to degree DZ+p v
LZ=DZ+p*v+1
def subs_p(a):  # a(W) -> a(Z^p) truncated
    r=[Fr(0)]*LZ
    for k,x in enumerate(a):
        if k*p<LZ: r[k*p]=x
    return r
UinvZ=[[subs_p(Uinv[i][j]) for j in range(4)] for i in range(4)]
Phi_shift=[[None]*4 for _ in range(4)]
for i in range(1):   # first row only
    for j in range(4):
        s=[Fr(0)]*LZ
        for k in range(4):
            s=add(s,scal(Lam[k],mul(U[i][k],UinvZ[k][j],LZ)))
        Phi_shift[i][j]=s
def vp(x):
    if x==0: return 99
    n,d=x.numerator,x.denominator; k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
Fp=[F[n] if n<p else 0 for n in range(LZ)]
row=Phi_shift[0][0]
print("Phi00 Laurent part (coeffs Z^-k, k=1..p*v):", [ (k, vp(row[p*v-k])) for k in range(1,p*v+1) if row[p*v-k]!=0][:8])
diff=[row[p*v+n]-Fp[n] for n in range(DZ)]
print("mu=%+dp: v_p(Phi00 - F_p) for coeffs 0..%d:"%(mu_sign,DZ-1), [vp(x) for x in diff])
for j in (1,2,3):
    r=Phi_shift[0][j]
    print(f"  Phi0{j}: min v_p over coeffs (incl. Laurent):", min(vp(x) for x in r if x!=0), " Laurent terms:",sum(1 for k in range(p*v) if r[k]!=0))
