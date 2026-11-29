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
b0p=[Fr(0)]*LZ
for k,c in enumerate(b[0]):
    if k*p<LZ: b0p[k*p]=c
def mul(x,y):
    r=[Fr(0)]*LZ
    for i,u in enumerate(x):
        if u:
            for j in range(LZ-i): r[i+j]+=u*y[j]
    return r
E={}
def entry(kl):
    if kl not in E:
        k,l=kl; E[kl]=[x-y for x,y in zip(C[k][l][0],mul(b0p,C[k][l][3]))][off:]
    return E[kl]
Fp=[Fr(F[n]) if n<p else Fr(0) for n in range(NC)]
# unknown entries; beta tied: (0,1)=beta/p,(1,2)=beta
def comb(L):
    s=[Fr(0)]*NC
    for kl,c in L.items():
        if c: s=[x+c*y for x,y in zip(s,entry(kl))]
    return s
Bser=[x/p+y for x,y in zip(entry((0,1)),entry((1,2)))]   # beta-direction series
dirs={'g02':entry((0,2)),'d03':entry((0,3)),'e32':entry((3,2)),'m33':entry((3,3)),'beta':Bser}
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
names=list(dirs)
Lam={(0,0):Fr(1),(1,1):Fr(p),(2,2):Fr(p*p)}
cur=comb(Lam)
total={nm:Fr(0) for nm in names}
for level in (1,2):
    # want (cur + sum y*p^e*dir - F_p)/p^(level-1) ≡ polynomial(deg<=d) mod p, anchored exact for n<p at level 1
    target=[(x-y)/Fr(p)**(level-1) for x,y in zip(cur,Fp)]
    cols=[];scl=[]
    for nm in names:
        mv=min(vp(x) for x in dirs[nm])
        e=(level-1)-mv            # contribution p^e*dir has valuation >= level-1
        e=max(e,0) if level==1 else e
        cols.append([mod(x*Fr(p)**e/Fr(p)**(level-1)) for x in dirs[nm]]); scl.append(e)
    tg=[mod(x) for x in target]
    sol=None
    for d in ([p-1] if level==1 else range(p,NC-25)):
        rows=[];rhs=[]
        rng=list(range(d+1,NC))
        if level==1: rng=list(range(NC))   # exact: Phi00 ≡ F_p mod p for all n
        for n in rng: rows.append([c[n] for c in cols]); rhs.append((-tg[n])%p)
        ok,s,rk=linsolve(rows,rhs)
        if ok: sol=(d,s,rk,len(rows)); break
    if not sol: print("level",level,": no solution"); break
    d,s,rk,ne=sol
    print(f"level {level}: consistent; poly deg<={d}; {ne} eqs, rank {rk}")
    for i,nm in enumerate(names):
        y=s.get(i,0); total[nm]+=Fr(y)*Fr(p)**scl[i]
    Lfull={**Lam}
    cur=[x for x in comb(Lam)]
    for i,nm in enumerate(names):
        cur=[x+total[nm]*y for x,y in zip(cur,dirs[nm])]
    print("   cumulative entries:",{nm:(str(total[nm]) ) for nm in names})
    if level==2:
        P=[mod((x-y)/p) for x,y in zip(cur,Fp)]
        nz=[i for i,x in enumerate(P) if x]
        print("   correction P(Z) degree:",max(nz) if nz else None)
