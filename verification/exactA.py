# exact quadratic relation A(Z) for F = sum b_n Z^n (x=1/11, Z=z/121): sum_{i<=j} c_ij(Z) th^i F th^j F = 0, deg c_ij <= 14
import pickle
from fractions import Fraction as Fr
from math import comb
from util import ratrec
def isprime(n):
    if n<2: return False
    for d in (2,3,5,7,11,13,17,19,23,29,31,37):
        if n%d==0: return n==d
    dd=n-1;s=0
    while dd%2==0: dd//=2;s+=1
    for a_ in (2,3,5,7,11,13,17,19,23,29,31,37):
        x=pow(a_,dd,n)
        if x in (1,n-1): continue
        for _ in range(s-1):
            x=x*x%n
            if x==n-1: break
        else: return False
    return True
N=240; DEG=14
G,h,F,lam=pickle.load(open('frobdata_110.pkl','rb'))
b=[int(F[n]) for n in range(len(F))]
# need more terms of F: compute b_n directly
def Sx(n): return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*11**(2*n-i-j) for i in range(n+1) for j in range(n+1))
b=[Sx(n) for n in range(N)]
pairs=[(i,j) for i in range(4) for j in range(i,4)]
labels=[(i,j,e) for (i,j) in pairs for e in range(DEG+1)]
def nullvec(P):
    th=[[pow(n,k,P)*b[n]%P for n in range(N)] for k in range(4)]
    prods={}
    for (i,j) in pairs:
        r=[0]*N
        for s in range(N):
            if th[i][s]:
                for t in range(N-s): r[s+t]=(r[s+t]+th[i][s]*th[j][t])%P
        prods[(i,j)]=r
    m=len(labels)
    M=[[ (prods[(i,j)][n-e] if n-e>=0 else 0) for (i,j,e) in labels] for n in range(N)]
    piv=[];rr=0
    for c in range(m):
        pv=next((k for k in range(rr,N) if M[k][c]%P),None)
        if pv is None: continue
        M[rr],M[pv]=M[pv],M[rr]; iv=pow(M[rr][c],-1,P); M[rr]=[x*iv%P for x in M[rr]]
        for k in range(N):
            if k!=rr and M[k][c]%P:
                f=M[k][c]; M[k]=[(u-f*w)%P for u,w in zip(M[k],M[rr])]
        piv.append(c); rr+=1
    free=[c for c in range(m) if c not in piv]; assert len(free)==1,len(free)
    v=[0]*m; v[free[0]]=1
    for row,c in enumerate(piv): v[c]=(-M[row][free[0]])%P
    # normalize: first nonzero label -> 1
    k=next(i for i,x in enumerate(v) if x); iv=pow(v[k],-1,P)
    return [x*iv%P for x in v],k
ps=[];q=(1<<62)
while len(ps)<6:
    q-=1
    if isprime(q): ps.append(q)
vs=[nullvec(P) for P in ps]
assert len({k for _,k in vs})==1
Mod=1;R=[0]*len(labels)
for P,(v,_) in zip(ps,vs):
    for i in range(len(labels)):
        t=((v[i]-R[i])*pow(Mod,-1,P))%P; R[i]+=Mod*t
    Mod*=P
coef={}
for i,l in enumerate(labels):
    a_,d_=ratrec(R[i],Mod); coef[l]=Fr(a_,d_)
# exact verification on all N terms
th=[[n**k*b[n] for n in range(N)] for k in range(4)]
ok=True
for n in range(N):
    s=Fr(0)
    for (i,j,e),c in coef.items():
        if c:
            m_=n-e
            if m_<0: continue
            s+=c*sum(th[i][r]*th[j][m_-r] for r in range(m_+1))
    if s!=0: ok=False; break
print("exact quadratic relation verified on",N,"terms:",ok)
pickle.dump(coef,open('exactA.pkl','wb'))
