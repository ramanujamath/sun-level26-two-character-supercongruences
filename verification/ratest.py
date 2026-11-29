import pickle, random
from fractions import Fraction as Fr
p,v,LZ,C,F=pickle.load(open('contrib_17_long.pkl','rb'))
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
cache={}
def entry(kl):
    if kl not in cache:
        k,l=kl; cache[kl]=[x-y for x,y in zip(C[k][l][0],mul(b0p,C[k][l][3]))]
    return cache[kl]
Fp=[F[n] if n<p else 0 for n in range(LZ)]
def phi00(L):
    s=[Fr(0)]*LZ
    for kl,c in L.items(): s=[x+c*y for x,y in zip(s,entry(kl))]
    return s[off:]
def BM(seq):
    # Berlekamp-Massey over F_p; returns connection polynomial C (C[0]=1)
    Cp=[1];Bp=[1];L=0;m=1;bb=1
    for n in range(len(seq)):
        d=seq[n]
        for i in range(1,L+1): d=(d+Cp[i]*seq[n-i])%p
        if d==0: m+=1; continue
        T=Cp[:]; coef=d*pow(bb,-1,p)%p
        Cp=Cp+[0]*(len(Bp)+m-len(Cp))
        for i,x in enumerate(Bp): Cp[i+m]=(Cp[i+m]-coef*x)%p
        if 2*L<=n: L=n+1-L; Bp=T; bb=d; m=1
        else: m+=1
    return Cp[:L+1],L
# Delta in Z mod p (reversed connection poly corresponds to denominator)
D=[1771561,-10160854,13452901,-7400380,656100]
DZ=[(c*121**i)%p for i,c in enumerate(D)]
def pmulp(a,b_):
    r=[0]*(len(a)+len(b_)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b_): r[i+j]=(r[i+j]+x*y)%p
    return r
def report(name,s):
    seq=[mod(x) for x in s[:NC]]
    Cp,L=BM(seq)
    # denominator polynomial q(Z) = sum C_i Z^i ; compare with powers of Delta
    k=None
    Dk=[1]
    for kk in range(0,12):
        if len(Dk)-1==L:
            # check proportional
            ratio=None; ok=True
            for x,y in zip(Cp,Dk):
                if y==0 and x!=0: ok=False;break
                if y!=0:
                    r=x*pow(y,-1,p)%p
                    if ratio is None: ratio=r
                    elif r!=ratio: ok=False;break
            if ok: k=kk
        Dk=pmulp(Dk,DZ)
    print(f"{name}: linear complexity L={L} (of {NC} terms){'  denominator = Delta^%d'%k if k is not None else ''}")
for mu in (p,-p):
    for g in (0,8):
        L={(0,0):Fr(1),(1,1):Fr(p),(2,2):Fr(p*p),(3,3):Fr(mu),(0,2):Fr(g)}
        s=phi00(L)
        minv=min(vp(x) for x in s)
        report(f"Phi'00 mu={mu:+d} Lam02={g} (min v_p {minv})",s)
        d=[(x-y)/p for x,y in zip(s,Fp)]
        if min(vp(x) for x in d)>=0: report(f"   (Phi'00 - F_p)/p",d)
random.seed(0)
report("control random",[Fr(random.randrange(p)) for _ in range(NC)])
print("--- solving for Lambda making Delta^k * Phi'00 polynomial mod p ---")
free=[(0,2),(0,3),(3,2),(3,3),(0,1),(1,2)]
base=phi00({(0,0):Fr(1),(1,1):Fr(p),(2,2):Fr(p*p)})
cols=[]; scal=[]
for kl in free:
    s=entry(kl)[off:]
    if kl==(0,1): s=[x/p for x in s]          # beta-type: (0,1) carries 1/p with (1,2)
    mv=min(vp(x) for x in s)
    sc=Fr(p)**(-mv) if mv<0 else Fr(1)
    cols.append([mod(x*sc) for x in s[:NC]]); scal.append((kl,mv))
bse=[mod(x) for x in base[:NC]]
print("scalings (entry, min v_p):",scal)
def Dpow(k):
    Dk=[1]
    for _ in range(k): Dk=pmulp(Dk,DZ)
    return Dk
def solve(k,d):
    Dk=Dpow(k)
    # equations: coefficient n of Dk*(bse + sum x_i col_i) = 0 for d < n < NC
    rows=[];rhs=[]
    for n in range(d+1,NC):
        row=[sum(Dk[j]*c[n-j] for j in range(len(Dk)) if 0<=n-j<NC)%p for c in cols]
        r=(-sum(Dk[j]*bse[n-j] for j in range(len(Dk)) if 0<=n-j<NC))%p
        rows.append(row); rhs.append(r)
    m=len(cols); M=[row+[r] for row,r in zip(rows,rhs)]; piv=[];rr=0
    for c in range(m):
        pv=next((i for i in range(rr,len(M)) if M[i][c]%p),None)
        if pv is None: continue
        M[rr],M[pv]=M[pv],M[rr]; iv=pow(M[rr][c],-1,p); M[rr]=[x*iv%p for x in M[rr]]
        for i in range(len(M)):
            if i!=rr and M[i][c]%p:
                f=M[i][c]; M[i]=[(a_-f*b_)%p for a_,b_ in zip(M[i],M[rr])]
        piv.append(c); rr+=1
    consistent=all(any(x%p for x in row[:m]) or row[m]%p==0 for row in M)
    sol={free[c]:M[i][m] for i,c in enumerate(piv)} if consistent else None
    return consistent,len(rows),sol
for k in range(0,12):
    for d in range(10,NC-12,5):
        ok,neq,sol=solve(k,d)
        if ok:
            print(f"k={k} numerator deg<={d}: consistent with {neq} equations; solution {sol}"); break
print('--- check ---')
ok,neq,sol=solve(0,10)
seq=bse[:]
for (kl,mv),c,col in zip(scal,[sol.get(f,0) for f in free],cols):
    seq=[(a_+c*b_)%p for a_,b_ in zip(seq,col)]
print("resulting Phi'00 mod p, first 20 coeffs:",seq[:20])
print("F_p mod p                              :",[mod(Fr(x)) for x in Fp[:20]])
print("nonzero beyond deg 10?",any(seq[11:]))
print('--- with low-degree anchoring Phi00 = F_p for n<p ---')
Fpm=[mod(Fr(x)) for x in Fp[:NC]]
def solve2(k,d,anch=p):
    Dk=Dpow(k); rows=[];rhs=[]
    for n in range(anch):
        rows.append([c[n] for c in cols]); rhs.append((Fpm[n]-bse[n])%p)
    for n in range(d+1,NC):
        rows.append([sum(Dk[j]*c[n-j] for j in range(len(Dk)) if 0<=n-j<NC)%p for c in cols])
        rhs.append((-sum(Dk[j]*bse[n-j] for j in range(len(Dk)) if 0<=n-j<NC))%p)
    m=len(cols); M=[row+[r] for row,r in zip(rows,rhs)]; piv=[];rr=0
    for c in range(m):
        pv=next((i for i in range(rr,len(M)) if M[i][c]%p),None)
        if pv is None: continue
        M[rr],M[pv]=M[pv],M[rr]; iv=pow(M[rr][c],-1,p); M[rr]=[x*iv%p for x in M[rr]]
        for i in range(len(M)):
            if i!=rr and M[i][c]%p:
                f=M[i][c]; M[i]=[(a_-f*b_)%p for a_,b_ in zip(M[i],M[rr])]
        piv.append(c); rr+=1
    consistent=all(any(x%p for x in row[:m]) or row[m]%p==0 for row in M)
    return consistent,len(rows),({free[c]:M[i][m] for i,c in enumerate(piv)} if consistent else None),len(piv)
found=False
for k in range(0,12):
    for d in range(p-1,NC-10,4):
        ok,neq,sol,rk=solve2(k,d)
        if ok:
            print(f"k={k} deg<={d}: consistent, {neq} eqs, rank {rk}, solution {sol}"); found=True; break
    if found: break
if not found: print("no consistent (k,d) with anchoring")
print('--- mod p^2 level ---')
Lam0={(0,0):Fr(1),(1,1):Fr(p),(2,2):Fr(p*p),(3,3):Fr(p),(3,2):Fr(p)}
s0=phi00(Lam0)
print("check Phi'00(Lam0) - F_p min v_p over all coeffs:",min(vp(x-y) for x,y in zip(s0,Fp)))
s1=[(x-y)/p for x,y in zip(s0,Fp)]
print("min v_p of s1:",min(vp(x) for x in s1))
report("s1=(Phi'00-F_p)/p  [Lam0, no corrections]",s1)
# corrections at next order
cols2=[];sc2=[]
for kl in free:
    s=entry(kl)[off:]
    if kl==(0,1): s=[x/p for x in s]
    mv=min(vp(x) for x in s)
    e=1-mv            # correction p^e * y contributes p^(e+mv) * unit -> divided by p gives v>=0
    cols2.append([mod(x*Fr(p)**e/p) for x in s[:NC]]); sc2.append((kl,e))
bse2=[mod(x) for x in s1[:NC]]
def solve3(k,d):
    Dk=Dpow(k); rows=[];rhs=[]
    for n in range(d+1,NC):
        rows.append([sum(Dk[j]*c[n-j] for j in range(len(Dk)) if 0<=n-j<NC)%p for c in cols2])
        rhs.append((-sum(Dk[j]*bse2[n-j] for j in range(len(Dk)) if 0<=n-j<NC))%p)
    m=len(cols2); M=[row+[r] for row,r in zip(rows,rhs)]; piv=[];rr=0
    for c in range(m):
        pv=next((i for i in range(rr,len(M)) if M[i][c]%p),None)
        if pv is None: continue
        M[rr],M[pv]=M[pv],M[rr]; iv=pow(M[rr][c],-1,p); M[rr]=[x*iv%p for x in M[rr]]
        for i in range(len(M)):
            if i!=rr and M[i][c]%p:
                f=M[i][c]; M[i]=[(a_-f*b_)%p for a_,b_ in zip(M[i],M[rr])]
        piv.append(c); rr+=1
    consistent=all(any(x%p for x in row[:m]) or row[m]%p==0 for row in M)
    return consistent,len(rows),({free[c]:M[i][m] for i,c in enumerate(piv)} if consistent else None),len(piv)
print("correction scalings:",sc2)
hit=False
for k in range(0,12):
    for d in range(4,NC-10,4):
        ok,neq,sol,rk=solve3(k,d)
        if ok and neq>rk+15:
            print(f"k={k} deg<={d}: consistent, {neq} eqs, rank {rk}, corrections {sol}"); hit=True; break
    if hit: break
if not hit: print("no rational form found for s1 with Delta^k denominators")
