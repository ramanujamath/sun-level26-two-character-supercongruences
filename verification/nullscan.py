import pickle, subprocess, sys
from fractions import Fraction as Fr
src=open('cmfrob2.py').read().replace("fn=sys.argv[1]","fn='contrib_47_xl.pkl'").replace("tail=int(sys.argv[2]) if len(sys.argv)>2 else 30","tail=25")
pre,post=src.split("for level in (1,2):")
exec(pre)
# run level 1 and capture level-2 system, then report free direction
level=1
exec(("for level in (1,):"+post.split("cur,L=current()\nM2=p*p")[0]))
cur,_=current()
level=2
tgt=[[(cur[0][n]-Fp[n])/p for n in range(NC)]]+[[cur[j][n]/p for n in range(NC)] for j in (1,2,3)]
scl=[];cols=[]
for nm in names:
    mv=min(vp(x) for j in range(4) for x in D[nm][j]); e=max(1-mv,0); scl.append(e)
    cols.append([[mod(x*Fr(p)**e/p) for x in D[nm][j]] for j in range(4)])
tg=[[mod(x) for x in t] for t in tgt]
rows=[];rhs=[]
for j in range(4):
    for n in range(NC-25,NC): rows.append([c[j][n] for c in cols]); rhs.append((-tg[j][n])%p)
ok,s,rk=linsolve(rows,rhs)
print("rank",rk,"pivots->",{names[c]:v for c,v in s.items()}, "scalings",dict(zip(names,scl)))
free=[i for i in range(len(names)) if i not in s]
print("free directions:",[names[i] for i in free])
