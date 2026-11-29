import pickle
from hpsolve import Q, C
from fractions import Fraction as Fr
Ms=[pickle.load(open(f'hpM{w}.pkl','rb')) for w in (1,2,3,4)]
def sub(A,B): return [[A[i][j]-B[i][j] for j in range(4)] for i in range(4)]
I=[[Q(1 if i==j else 0) for j in range(4)] for i in range(4)]
ds=[]
for M in Ms:
    E=sub(M,I); i=max(range(4),key=lambda r:sum(abs(x.c()) for x in E[r])); v=E[i]
    k=max(range(4),key=lambda j:abs(v[j].c())); ds.append([x/v[k] for x in v])
def vm(v,M): return [sum((v[k]*M[k][j] for k in range(4)),Q(0)) for j in range(4)]
c=[[None]*4 for _ in range(4)]
for i,M in enumerate(Ms):
    for j in range(4):
        w=vm(ds[j],M); w=[a-b for a,b in zip(w,ds[j])]
        k=max(range(4),key=lambda t:abs(ds[i][t].c()))
        c[i][j]=w[k]/ds[i][k]
for i in range(4): print([f"{c[i][j].c():.12g}" for j in range(4)])
print("products c_ij c_ji:")
for i in range(4): print([f"{(c[i][j]*c[j][i]).c():.15g}" for j in range(4)])
pickle.dump((ds,c),open('hpcart.pkl','wb'))
