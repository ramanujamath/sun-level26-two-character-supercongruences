import pickle, subprocess
from fractions import Fraction as Fr
src=open('cmfrob2.py').read().replace("fn=sys.argv[1]","fn='contrib_47_xl.pkl'").replace("tail=int(sys.argv[2]) if len(sys.argv)>2 else 30","tail=25")
pre=src.split("for level in (1,2):")[0]
exec(pre)
body=src.split("for level in (1,2):")[1].split("cur,L=current()\nM2=p*p")[0]
level=1
exec("for level in (1,):"+body)
cur,_=current(); level=2
tgt=[[(cur[0][n]-Fp[n])/p for n in range(NC)]]+[[cur[j][n]/p for n in range(NC)] for j in (1,2,3)]
scl=[];cols=[]
for nm in names:
    mv=min(vp(x) for j in range(4) for x in D[nm][j]); e=max(1-mv,0); scl.append(e)
    cols.append([[mod(x*Fr(p)**e/p) for x in D[nm][j]] for j in range(4)])
tg=[[mod(x) for x in t] for t in tgt]
rows=[];rhs=[]
for j in range(4):
    for n in range(NC-25,NC): rows.append([c[j][n] for c in cols]); rhs.append((-tg[j][n])%p)
m=len(names); M=[r+[h_] for r,h_ in zip(rows,rhs)]; piv=[];rr=0
for c in range(m):
    pv=next((i for i in range(rr,len(M)) if M[i][c]%p),None)
    if pv is None: continue
    M[rr],M[pv]=M[pv],M[rr]; iv=pow(M[rr][c],-1,p); M[rr]=[x*iv%p for x in M[rr]]
    for i in range(len(M)):
        if i!=rr and M[i][c]%p:
            f=M[i][c]; M[i]=[(a-f*b_)%p for a,b_ in zip(M[i],M[rr])]
    piv.append(c); rr+=1
free=[c for c in range(m) if c not in piv][0]
part=[0]*m; nullv=[0]*m; nullv[free]=1
for i,c in enumerate(piv): part[c]=M[i][m]; nullv[c]=(-M[i][free])%p
print("null vector:",dict(zip(names,nullv)))
M2=p*p
def m2(x): return x.numerator*pow(x.denominator,-1,M2)%M2
out={}
for y in range(p):
    sol=[(part[i]+y*nullv[i])%p for i in range(m)]
    tot2={nm:tot[nm]+Fr(sol[i])*Fr(p)**scl[i] for i,nm in enumerate(names)}
    LL=dict(base)
    for nm in names:
        for kl,c in dirs[nm].items(): LL[kl]=LL.get(kl,0)+tot2[nm]*c
    curr=comb(LL)
    pickle.dump((p,LL,[[m2(x) for x in r] for r in curr]),open('row0_47.pkl','wb'))
    line=[l for l in subprocess.run(['python3','cmeval.py','47'],capture_output=True,text=True).stdout.splitlines() if l.startswith('Phi*T charpoly')][0]
    out[y]=line.split(':')[1].strip()
hits=[y for y,r in out.items() if r=='[1, 62, 0, 0, 0]']
print("y giving predicted charpoly [1,62,0,0,0]:",hits)
print("sample:",{y:out[y] for y in list(out)[:4]})
