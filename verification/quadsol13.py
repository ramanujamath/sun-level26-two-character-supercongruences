# Solve P1 y = P2 y = 0 for y = sum g_ab lz^a lx^b/(a!b!), deg<=2, with q-part unknown (beta,gamma,delta)*F
import numpy as np, pickle
from math import comb
P0=2147483647
unk,ker,unk2,ker2=pickle.load(open('pfexact.pkl','rb'))
def tomod(c): return c.numerator*pow(c.denominator,P0-2,P0)%P0
ops=[]
for U,v in ((unk,ker[0]),(unk2,ker2[0])):
    ops.append([(a,b,k,l,tomod(c)) for (a,b,k,l),c in zip(U,v) if c])
M0=16
pts=[(N,M) for M in range(M0+1) for N in range(2*M+1)]
pid={p:i for i,p in enumerate(pts)}
F=np.zeros(len(pts),dtype=np.int64)
for n in range(M0+1):
    for i in range(n+1):
        for j in range(n+1):
            F[pid[(i+j,n)]]=(int(F[pid[(i+j,n)]])+comb(n,i)**2*comb(n,j)**2*comb(i+j,i))%P0
# unknowns: beta,gamma,delta, then series g10,g01,g00
nS=len(pts); nU=3+3*nS
lev={(1,0):0,(0,1):1,(0,0):2}
def apply(op,g):
    """g: dict (a,b)-> linear map: returns dict (a,b)-> vector over unknowns for each point.
    Represent each g_ab as matrix (nS x nU) mapping unknowns to series coefficients."""
    out={}
    for (a,b,k,l,c) in op:
        # theta_z^a theta_x^b on jet: (theta_z + Sz)^a (theta_x+Sx)^b
        # expand: sum_{i<=a,j<=b} C(a,i)C(b,j) theta_z^{a-i} theta_x^{b-j} g_{(e+i,f+j)}
        for (e,f) in [(0,0),(1,0),(0,1)]:
            for i in range(a+1):
                for j in range(b+1):
                    src=(e+i,f+j)
                    if src not in g: continue
                    Gm=g[src]
                    coef=comb(a,i)*comb(b,j)
                    # theta powers on series then shift by x^k z^l
                    T=np.zeros((nS,nU),dtype=np.int64)
                    for (N,M),r in pid.items():
                        if (N+k,M+l) in pid:
                            w=int(coef)*int(c)%P0*pow(M,a-i,P0)%P0*pow(N,b-j,P0)%P0
                            if w: T[pid[(N+k,M+l)]]=(T[pid[(N+k,M+l)]]+(Gm[r]*w)%P0)%P0
                    out[(e,f)]=(out.get((e,f),0)+T)%P0
    return out
def series_unknown(slot):
    Gm=np.zeros((nS,nU),dtype=np.int64)
    for r in range(nS): Gm[r,3+slot*nS+r]=1
    return Gm
def known_times(col,vec):
    Gm=np.zeros((nS,nU),dtype=np.int64); Gm[:,col]=vec; return Gm
g={(2,0):known_times(0,F),(1,1):known_times(1,F),(0,2):known_times(2,F),
   (1,0):series_unknown(0),(0,1):series_unknown(1),(0,0):series_unknown(2)}
rows=[]
for op in ops:
    res=apply(op,g)
    for key,T in res.items():
        # equations valid only for points with M <= M0-? : keep M<=M0-2
        for (N,M),r in pid.items():
            if M<=M0-2 and np.any(T[r]): rows.append(T[r])
A=np.array(rows,dtype=np.int64)%P0
def rank_null(A):
    A=A.copy(); m,n=A.shape; piv=[]; r=0
    for c in range(n):
        nz=np.nonzero(A[r:,c])[0]
        if len(nz)==0: continue
        k=r+nz[0]; A[[r,k]]=A[[k,r]]
        A[r]=A[r]*pow(int(A[r,c]),P0-2,P0)%P0
        col=A[:,c].copy(); col[r]=0
        for i in np.nonzero(col)[0]: A[i]=(A[i]-col[i]*A[r])%P0
        piv.append(c); r+=1
        if r==m: break
    return A[:r],piv
R,piv=rank_null(A)
free=[c for c in range(nU) if c not in piv]
# project kernel onto (beta,gamma,delta)
print("free vars",len(free))
# kernel vectors restricted to first 3
vecs=[]
for f in free:
    v=np.zeros(nU,dtype=np.int64); v[f]=1
    for i,c in enumerate(piv): v[c]=(-R[i,f])%P0
    vecs.append(v[:3])
nz=[v for v in vecs if np.any(v)]
print("kernel vectors with nonzero q-part:",len(nz))
for v in nz:
    b=int(v[0]); inv=pow(b,P0-2,P0) if b else None
    rr=[(int(x)*inv%P0) for x in v] if inv else list(map(int,v))
    # rational reconstruct small
    def rat(a):
        for d in range(1,200):
            n=a*d%P0
            if n<10**6: return f"{n}/{d}"
            if P0-n<10**6: return f"-{P0-n}/{d}"
        return str(a)
    print("(beta,gamma,delta) ~",[rat(x) for x in rr])
