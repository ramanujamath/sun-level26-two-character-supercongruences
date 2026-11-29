import pickle, subprocess
from fractions import Fraction as Fr
J0=pickle.load(open('J0.pkl','rb'))
p=47
exec(open('cmfrob2.py').read().split("base={(0,0)")[0].replace("fn=sys.argv[1]","fn='contrib_47_xl.pkl'"))
_,L,_=pickle.load(open('row0_47.pkl','rb'))
def T(A): return [[A[j][i] for j in range(4)] for i in range(4)]
def mm(A,B): return [[sum(A[i][k]*B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
best=[]
for y in range(p):
    LL=dict(L); LL[(0,1)]=Fr(y*p); LL[(1,2)]=Fr(y*p*p)
    Lam=[[Fr(LL.get((i,j),0)) for j in range(4)] for i in range(4)]
    X=mm(T(Lam),mm(J0,Lam)); D=[X[i][j]-p*p*J0[i][j] for i in range(4) for j in range(4)]
    m=min(vp(x) for x in D)
    best.append((m,y))
best.sort(reverse=True); print("best (min valuation, y):",best[:4])
y=best[0][1]
LL=dict(L); LL[(0,1)]=Fr(y*p); LL[(1,2)]=Fr(y*p*p)
M2=p*p
def m2(x): return x.numerator*pow(x.denominator,-1,M2)%M2
cur=comb(LL)
pickle.dump((p,LL,[[m2(x) for x in r] for r in cur]),open('row0_47.pkl','wb'))
print(subprocess.run(['python3','cmeval.py','47'],capture_output=True,text=True).stdout.splitlines()[-3])
