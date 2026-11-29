# Exact verification of the creative-telescoping certificates for P1 F = 0 and P2 F = 0.
# t(n,s,i) = C(n,i)^2 C(n,s-i)^2 C(s,i);  E(n,s,i) = sum_{a,b,k,l} c_{abkl} (n-l)^a (s-k)^b t(n-l,s-k,i);
# claim: E = G(n,s,i+1) - G(n,s,i) with G = R t, R = Rnum(n,s,i)/scale(n,s); checked as an identity of
# rational functions in (n,s,i), using t(n-l,s-k,i)/t(n,s,i) and t(n,s,i+1)/t(n,s,i).
import pickle, sys
from fractions import Fraction as Fr
from collections import defaultdict
def padd(a,b,sg=1):
    r=defaultdict(Fr); 
    for k,v in a.items(): r[k]+=v
    for k,v in b.items(): r[k]+=sg*v
    return {k:v for k,v in r.items() if v}
def pmul(a,b):
    r=defaultdict(Fr)
    for k1,v1 in a.items():
        for k2,v2 in b.items():
            r[(k1[0]+k2[0],k1[1]+k2[1],k1[2]+k2[2])]+=v1*v2
    return {k:v for k,v in r.items() if v}
def lin(cn,cs,ci,c0):  # cn*n+cs*s+ci*i+c0
    d={}
    if cn: d[(1,0,0)]=Fr(cn)
    if cs: d[(0,1,0)]=Fr(cs)
    if ci: d[(0,0,1)]=Fr(ci)
    if c0: d[(0,0,0)]=Fr(c0)
    return d
ONE={(0,0,0):Fr(1)}
def ppow(a,e):
    r=ONE
    for _ in range(e): r=pmul(r,a)
    return r
def ratio(k,l):  # t(n-l,s-k,i)/t(n,s,i) as (num,den)
    num=ONE; den=ONE
    for m in range(l): den=pmul(den,ppow(lin(1,0,0,-m),4))
    for m in range(k): den=pmul(den,lin(0,1,0,-m))
    for m in range(l): num=pmul(num,ppow(lin(1,0,-1,-m),2))
    for m in range(k): num=pmul(num,ppow(lin(0,1,-1,-m),3))
    d=k-l
    if d>0:
        for m in range(1,d+1): den=pmul(den,ppow(lin(1,-1,1,m),2))
    elif d<0:
        for m in range(-d): num=pmul(num,ppow(lin(1,-1,1,-m),2))
    return num,den
def fadd(f,g):
    return (padd(pmul(f[0],g[1]),pmul(g[0],f[1])), pmul(f[1],g[1]))
def shift_i(p,c):  # p(n,s,i+c)
    r={}
    for (a,b,e),v in p.items():
        r=padd(r,pmul({(a,b,0):v},ppow(lin(0,0,1,c),e)))
    return r
def check(name,op,Rcoef,scale):
    # E/t
    tot=({},ONE)
    for (a,b,k,l),c in op:
        if not c: continue
        num,den=ratio(k,l)
        w=pmul(ppow(lin(1,0,0,-l),a),ppow(lin(0,1,0,-k),b))
        tot=fadd(tot,(pmul({(0,0,0):Fr(c)},pmul(w,num)),den))
    # R
    Rnum={}
    for e,poly in Rcoef.items():
        for (a,b),v in poly.items(): Rnum=padd(Rnum,{(a,b,e):v})
    rp_num=pmul(ppow(lin(1,0,-1,0),2),ppow(lin(0,1,-1,0),3)); rp_den=pmul(ppow(lin(0,0,1,1),3),ppow(lin(1,-1,1,1),2))
    rhs=fadd((pmul(shift_i(Rnum,1),rp_num),pmul(scale,rp_den)),({k:-v for k,v in Rnum.items()},scale))
    diff=padd(pmul(tot[0],rhs[1]),pmul(rhs[0],tot[1]),-1)
    print(name,"certificate identity holds:",not diff,"(terms in numerator of E/t:",len(tot[0]),")")
    return not diff
unk,ker,unk2,ker2=pickle.load(open(sys.argv[1],'rb'))
import os; D=os.path.dirname(os.path.abspath(__file__)); R1=pickle.load(open(os.path.join(D,'P1_R.pkl'),'rb')); R2=pickle.load(open(os.path.join(D,'P2_R.pkl'),'rb'))
sc1={(4,1,0):Fr(24)}          # 24 n^4 s
sc2=pmul({(0,1,0):Fr(2**10*9*13)},pmul(ppow(lin(1,0,0,0),4),ppow(lin(1,0,0,-1),4)))
ok1=check("P1",list(zip(unk,ker[0])),R1,sc1)
ok2=check("P2",list(zip(unk2,ker2[0])),R2,sc2)

