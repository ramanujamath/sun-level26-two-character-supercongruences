import pickle
from hpsolve import Q, C
from fractions import Fraction as Fr
from hpT0 import vm, coords, T0
bas,pi=pickle.load(open('hpT0.pkl','rb'))
Ms=[pickle.load(open(f'hpM{w}.pkl','rb')) for w in (1,2,3,4)]
def rat(q):
    r=Fr(q.r).limit_denominator(10**6); assert abs(float(q.r-r))<1e-40 and abs(float(q.i))<1e-40, q.c(); return r
def ratmat(M): return [[rat(x) for x in coords(bas,vm(bas[i],M))] for i in range(4)]
G=[ratmat(T0)]+[ratmat(M) for M in Ms]
for g in G: print([[str(x) for x in r] for r in g])
# solve M B M^T = B, B symmetric
idx=[(i,j) for i in range(4) for j in range(i,4)]
rows=[]
for M in G:
    for a in range(4):
        for b in range(a,4):
            row=[]
            for (i,j) in idx:
                # coefficient of B_ij in (M B M^T)_{ab} - B_ab
                v=M[a][i]*M[b][j]+(M[a][j]*M[b][i] if i!=j else 0)
                if (a,b)==(i,j): v-=1
                row.append(v)
            rows.append(row)
# nullspace over Fractions
import copy
A=copy.deepcopy(rows); n=len(idx); piv=[]; r=0
for c in range(n):
    k=next((i for i in range(r,len(A)) if A[i][c]!=0),None)
    if k is None: continue
    A[r],A[k]=A[k],A[r]; pv=A[r][c]; A[r]=[x/pv for x in A[r]]
    for i in range(len(A)):
        if i!=r and A[i][c]!=0:
            f=A[i][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
    piv.append(c); r+=1
free=[c for c in range(n) if c not in piv]
print("nullspace dim:",len(free))
sol=[Fr(0)]*n; fc=free[0]; sol[fc]=Fr(1)
for i,c in enumerate(piv): sol[c]=-A[i][fc]
Bm=[[Fr(0)]*4 for _ in range(4)]
for k,(i,j) in enumerate(idx): Bm[i][j]=Bm[j][i]=sol[k]
s=Fr(-2)/Bm[0][0]; Bm=[[x*s for x in r] for r in Bm]
print("B in basis (d1,d2,d3,d1T0):"); [print([str(x) for x in r]) for r in Bm]
def det(M):
    if len(M)==1: return M[0][0]
    return sum((-1)**j*M[0][j]*det([r[:j]+r[j+1:] for r in M[1:]]) for j in range(len(M)))
print("det B =",det(Bm))
pickle.dump((G,Bm),open('hpB.pkl','wb'))
