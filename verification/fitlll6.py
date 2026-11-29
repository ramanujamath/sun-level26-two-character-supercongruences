import pickle
from fractions import Fraction as Fr
from trunc import jac
from lll import lll
from lucas import lq
out=pickle.load(open('p3data.pkl','rb'))
q=lambda m,p: ((pow(m,p-1,p*p)-1)//p)%p
def run(name,labels,pmin=13,pmax=400):
    d={p:v for p,v in out[name].items() if v is not None and pmin<p<pmax}
    ps=sorted(d)
    def feat(l,p):
        ch,kind,m=l; s=1
        for c in ch: s*=jac(c%p,p)
        val=1 if kind is None else (q(m,p) if kind=='q' else lq(m,p))
        return (s*val)%p
    M=1; cols=[0]*(len(labels)+1)
    for p in ps:
        vals=[feat(l,p) for l in labels]+[(-d[p])%p]
        for i,vv in enumerate(vals):
            t=((vv-cols[i])*pow(M,-1,p))%p; cols[i]+=M*t
        M*=p
    n=len(cols); K=10**6
    B=[[1 if i==j else 0 for j in range(n)]+[K*cols[i]] for i in range(n)]+[[0]*n+[K*M]]
    R=lll(B); best=None
    for r in R:
        if r[-1]==0 and r[n-1]!=0 and (best is None or max(map(abs,r[:n]))<max(map(abs,best[:n]))): best=r
    if best and max(map(abs,best[:n]))<3000:
        w=best[:n]; print(name,len(ps),"primes:",{str(l):Fr(c,w[-1]) for l,c in zip(labels,w[:-1]) if c},flush=True); return True
    print(name,len(ps),"primes: none (shortest",best and max(map(abs,best[:n])),")",flush=True); return False
def basis(chs,qs,lucs):
    L=[]
    for ch in chs:
        L.append((ch,None,None))
        for m in qs: L.append((ch,'q',m))
        for D in lucs: L.append((ch,'L',D))
    return L
run('r15',basis([(),(5,)],[3,5,7],[5]))
run('one',basis([(),(5,)],[3,5],[5]))
run('q14',basis([(),(2,)],[2,3],[2]))
run('s2',basis([(-2,),(5,)],[2,3],[5]))
run('s1',basis([(-39,),(13,)],[3,11],[13]))
