import pickle, sys
from fractions import Fraction as Fr
fn=sys.argv[1]
p,v,LZ,C,F=pickle.load(open(fn,'rb'))
Q,b=pickle.load(open('regframe.pkl','rb'))
off=p*v; NC=LZ-off
def mod(x): return x.numerator*pow(x.denominator,-1,p)%p
def vp(x):
    if x==0: return 99
    n,d=x.numerator,x.denominator; k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
def mul(x,y):
    r=[Fr(0)]*LZ
    for i,u in enumerate(x):
        if u:
            for j in range(LZ-i): r[i+j]+=u*y[j]
    return r
def subsp(poly):
    out=[Fr(0)]*LZ
    for k,c in enumerate(poly):
        if k*p<LZ: out[k*p]=c
    return out
ZQ=[Fr(0)]+Q
bp=[subsp(bi) for bi in b]; ZQp=subsp(ZQ)
cache={}
def regrow(kl):
    # reg-frame row0 contribution (4 series) of unit Lambda entry kl
    if kl in cache: return cache[kl]
    k,l=kl; J=[C[k][l][j] for j in range(4)]
    out=[[x-y for x,y in zip(J[j],mul(bp[j],J[3]))][off:] for j in range(3)]
    out.append(mul(ZQp,J[3])[off:])
    cache[kl]=out; return out
def comb(L):
    s=[[Fr(0)]*NC for _ in range(4)]
    for kl,c in L.items():
        if c:
            r=regrow(kl); s=[[x+c*y for x,y in zip(s[j],r[j])] for j in range(4)]
    return s
dirs={'g02':{(0,2):Fr(1)},'d03':{(0,3):Fr(1)},'e32':{(3,2):Fr(1)},'m33':{(3,3):Fr(1)},'beta':{(0,1):Fr(1,p),(1,2):Fr(1)}}
D={nm:comb(L) for nm,L in dirs.items()}
names=list(D)
Fp=[Fr(F[n]) if n<p else Fr(0) for n in range(NC)]
def linsolve(rows,rhs):
    m=len(rows[0]); M=[r+[h] for r,h in zip(rows,rhs)]; piv=[];rr=0
    for c in range(m):
        pv=next((i for i in range(rr,len(M)) if M[i][c]%p),None)
        if pv is None: continue
        M[rr],M[pv]=M[pv],M[rr]; iv=pow(M[rr][c],-1,p); M[rr]=[x*iv%p for x in M[rr]]
        for i in range(len(M)):
            if i!=rr and M[i][c]%p:
                f=M[i][c]; M[i]=[(a-f*b_)%p for a,b_ in zip(M[i],M[rr])]
        piv.append(c); rr+=1
    ok=all(any(x%p for x in r[:m]) or r[m]%p==0 for r in M)
    return ok,({c:M[i][m] for i,c in enumerate(piv)} if ok else None),len(piv)
base={(0,0):Fr(1),(1,1):Fr(p),(2,2):Fr(p*p)}
tot={nm:Fr(0) for nm in names}
def current():
    L=dict(base)
    for nm in names:
        for kl,c in dirs[nm].items(): L[kl]=L.get(kl,0)+tot[nm]*c
    return comb(L),L
tail=int(sys.argv[2]) if len(sys.argv)>2 else 30
for level in (1,2):
    cur,_=current()
    tgt=[[(cur[0][n]-Fp[n])/Fr(p)**(level-1) for n in range(NC)]]+[[cur[j][n]/Fr(p)**(level-1) for n in range(NC)] for j in (1,2,3)]
    scl=[]; cols=[]
    for nm in names:
        mv=min(vp(x) for j in range(4) for x in D[nm][j])
        e=max((level-1)-mv,0); scl.append(e)
        cols.append([[mod(x*Fr(p)**e/Fr(p)**(level-1)) for x in D[nm][j]] for j in range(4)])
    tg=[[mod(x) for x in t] for t in tgt]
    rows=[];rhs=[]
    if level==1:
        for n in range(NC): rows.append([c[0][n] for c in cols]); rhs.append((-tg[0][n])%p)
    else:
        for j in range(4):
            for n in range(NC-tail,NC): rows.append([c[j][n] for c in cols]); rhs.append((-tg[j][n])%p)
    ok,s,rk=linsolve(rows,rhs)
    print(f"level {level}: {len(rows)} eqs, rank {rk}, consistent {ok}")
    if not ok: break
    for i,nm in enumerate(names): tot[nm]+=Fr(s.get(i,0))*Fr(p)**scl[i]
cur,L=current()
M2=p*p
def m2(x): return x.numerator*pow(x.denominator,-1,M2)%M2
print("check Phi'00 - F_p mod p:",min(vp(cur[0][n]-Fp[n]) for n in range(NC)))
for j in range(4):
    r=[m2(x) for x in cur[j]]; nz=[i for i,x in enumerate(r) if x]
    print(f"row0[{j}] mod p^2 last nonzero {max(nz) if nz else None} / {NC}")
print("Lambda:",{k:str(v_) for k,v_ in L.items() if v_})
pickle.dump((p,L,[[m2(x) for x in r] for r in cur]),open(f'row0_{p}.pkl','wb'))
