import pickle,sys
from math import comb
p=int(sys.argv[1]); DEG=int(sys.argv[2])
_,_,row0=pickle.load(open(f'row0_{p}.pkl','rb'))
M2=p*p; inv=lambda a,M=p: pow(a%M,-1,M)
x=inv(11,M2)
fact=[1]*(3*p)
for i in range(1,3*p): fact[i]=fact[i-1]*i
H=[0]*(2*p)
from fractions import Fraction as Fr
Hh=[Fr(0)]
for k in range(1,2*p): Hh.append(Hh[-1]+Fr(1,k))
def mod(q,M): return q.numerator*inv(q.denominator,M)%M
b=[];h=[]
for n in range(p):
    s=0; g=Fr(0)
    for i in range(n+1):
        for j in range(n+1):
            c=comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
            s+=c*Fr(1,11)**(i+j)
            g+=c*Fr(1,11)**(i+j)*(2*Hh[i+j]-3*Hh[i]-3*Hh[j]+2*Hh[n-i]+2*Hh[n-j])
    b.append(mod(s*121**n,M2)); h.append(mod(g*121**n/500,p))
# P mod p
J=int(sys.argv[3]) if len(sys.argv)>3 else 0
P=[0]*len(row0[0])
for n,c in enumerate(row0[J]):
    d=(c-(b[n] if (n<p and J==0) else 0))%M2; assert d%p==0,(n,d); P[n]=d//p
deg=max(n for n,c in enumerate(P) if c%p) ; print("deg P",deg)
bm=[c%p for c in b]
basis=[]
for k in range(4): basis.append(("thF%d"%k,[(n**k)*bm[n]%p for n in range(p)]))
for k in range(4): basis.append(("thH%d"%k,[(n**k)*h[n]%p for n in range(p)]))
import glob
GG,hh,_,_=pickle.load(open(sorted(glob.glob('frobdata_*.pkl'),key=lambda f:int(f[9:-4]))[-1],'rb'))
for jj in (1,2):
    g=[GG[jj][n] for n in range(p)]
    basis.append(("G%d"%jj,[q.numerator*inv(q.denominator)%p for q in g]))
    basis.append(("thG%d"%jj,[n*q.numerator*inv(q.denominator)%p for n,q in enumerate(g)]))
hchk=[q.numerator*inv(q.denominator)%p for q in hh[:p]]
print("h matches frobdata h:",hchk==h)
KEEP=sys.argv[4].split(',') if len(sys.argv)>4 else None
if KEEP: basis=[bb for bb in basis if bb[0] in KEEP]
L=len(P)
cols=[];names=[]
for nm,u in basis:
    for m in range(DEG+1):
        v=[0]*L
        for n,c in enumerate(u):
            if n+p*m<L: v[n+p*m]=c
        cols.append(v); names.append((nm,m))
# also extra rows of first row? solve P = sum coeff*col mod p
rows=[[cols[c][n] for c in range(len(cols))]+[P[n]%p] for n in range(L)]
m=len(cols); piv=[]; r=0
for c in range(m):
    pv=next((i for i in range(r,L) if rows[i][c]%p),None)
    if pv is None: continue
    rows[r],rows[pv]=rows[pv],rows[r]; iv=inv(rows[r][c]); rows[r]=[v*iv%p for v in rows[r]]
    for i in range(L):
        if i!=r and rows[i][c]%p:
            f=rows[i][c]; rows[i]=[(a-f*bb)%p for a,bb in zip(rows[i],rows[r])]
    piv.append(c); r+=1
ok=all(rows[i][m]%p==0 for i in range(r,L))
print("rank",r,"of",m,"consistent:",ok)
if ok:
    sol={names[c]:rows[i][m] for i,c in enumerate(piv) if rows[i][m]}
    print(sol)
