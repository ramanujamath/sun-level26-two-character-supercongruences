import pickle,sys,itertools
from fractions import Fraction as Fr
p=int(sys.argv[1]); keys,diff=pickle.load(open(f'def2_{p}.pkl','rb'))
def vp(q):
    if q==0: return 99
    n,d=q.numerator,q.denominator;k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
best=[]
for a,b,c in itertools.product(range(-8,9),repeat=3):
    if (a,b,c)==(0,0,0): continue
    v=min(vp(a*diff[k][(2,0)]+b*diff[k][(1,1)]+c*diff[k][(0,2)]) for k in keys)
    best.append((v,(a,b,c)))
best.sort(reverse=True); print(best[:12])
