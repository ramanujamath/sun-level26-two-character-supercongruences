import pickle, sys, itertools
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); DZ=int(sys.argv[2]); N0=int(sys.argv[3])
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
U=[[None]*4 for _ in range(4)]
for i in range(4):
    for j in range(3):
        s=[Fr(0)]*N
        for k in range(min(i,j)+1): s=add(s,scal(comb(i,k),th(G[j-k],i-k)))
        U[i][j]=s
    U[i][3]=th(h,i)
L=N
def det(M):
    if len(M)==1: return M[0][0][:L]
    tot=[Fr(0)]*L
    for c in range(len(M)):
        tot=add(tot,scal((-1)**c,mul(M[0][c],det([row[:c]+row[c+1:] for row in M[1:]]),L)))
    return tot
D=det(U); v=next(i for i,x in enumerate(D) if x!=0)
adj=[[scal((-1)**(i+j),det([[U[r][c] for c in range(4) if c!=i] for r in range(4) if r!=j])) for j in range(4)] for i in range(4)]
u=D[v:]+[Fr(0)]*v
r=[Fr(0)]*L; r[0]=1/u[0]
for k in range(1,L): r[k]=-sum(u[i]*r[k-i] for i in range(1,k+1))/u[0]
Uinv=[[mul(adj[i][j],r,L) for j in range(4)] for i in range(4)]
LZ=DZ+p*v+1
def subs_p(a):
    out=[Fr(0)]*LZ
    for k,x in enumerate(a):
        if k*p<LZ: out[k*p]=x
    return out
UinvZ=[[subs_p(Uinv[l][j]) for j in range(4)] for l in range(4)]
def contrib(k,l,j): return mul(U[0][k],UinvZ[l][j],LZ)
pickle.dump((p,v,LZ,[[ [contrib(k,l,j) for j in range(4)] for l in range(4)] for k in range(4)],F),open(f'contrib_{p}.pkl','wb'))
print("saved; v=",v)
