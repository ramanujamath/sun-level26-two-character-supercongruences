import pickle, sys
from fractions import Fraction as Fr
exec(open('step1full.py').read().split("names=list(dirs)")[0].replace("fn=sys.argv[1]","fn=sys.argv[1]"))
# ---- determine Lambda (levels 1,2) as in step1full, but keep entries ----
names=list(dirs)
Lam={(0,0):Fr(1),(1,1):Fr(p),(2,2):Fr(p*p)}
cur=comb(Lam); total={nm:Fr(0) for nm in names}
for level in (1,2):
    target=[(x-y)/Fr(p)**(level-1) for x,y in zip(cur,Fp)]
    cols=[];scl=[]
    for nm in names:
        mv=min(vp(x) for x in dirs[nm]); e=(level-1)-mv
        if level==1: e=max(e,0)
        cols.append([mod(x*Fr(p)**e/Fr(p)**(level-1)) for x in dirs[nm]]); scl.append(e)
    tg=[mod(x) for x in target]; sol=None
    for d in ([p-1] if level==1 else range(p,NC-25)):
        rng=range(NC) if level==1 else range(d+1,NC)
        rows=[[c[n] for c in cols] for n in rng]; rhs=[(-tg[n])%p for n in rng]
        ok,s,rk=linsolve(rows,rhs)
        if ok: sol=s; break
    for i,nm in enumerate(names): total[nm]+=Fr(sol.get(i,0))*Fr(p)**scl[i]
    cur=comb(Lam)
    for nm in names: cur=[x+total[nm]*y for x,y in zip(cur,dirs[nm])]
LamF=dict(Lam); LamF[(0,2)]=total['g02']; LamF[(0,3)]=total['d03']; LamF[(3,2)]=total['e32']; LamF[(3,3)]=total['m33']
LamF[(0,1)]=total['beta']/p; LamF[(1,2)]=total['beta']
print("Lambda:",{k:str(v) for k,v in LamF.items()})
# ---- full row 0 in reg frame ----
def jetrow(j):
    s=[Fr(0)]*LZ
    for (k,l),c in LamF.items():
        if c: s=[x+c*y for x,y in zip(s,C[k][l][j])]
    return s
J=[jetrow(j) for j in range(4)]
def subsp(poly):
    out=[Fr(0)]*LZ
    for k,c in enumerate(poly):
        if k*p<LZ: out[k*p]=c
    return out
row0=[]
for j in range(3):
    row0.append([x-y for x,y in zip(J[j],mul(subsp(b[j]),J[3]))][off:])
ZQ=[Fr(0)]+Q
row0.append(mul(subsp(ZQ),J[3])[off:])
M2=p*p
def modp2(x): return x.numerator*pow(x.denominator,-1,M2)%M2
for j in range(4):
    r=[modp2(x) for x in row0[j]]
    nz=[i for i,x in enumerate(r) if x]
    print(f"row0[{j}] mod p^2: last nonzero index {max(nz) if nz else None} of {NC}; min v_p {min(vp(x) for x in row0[j])}")
pickle.dump((p,LamF,[[modp2(x) for x in r] for r in row0]),open(f'row0_{p}.pkl','wb'))
