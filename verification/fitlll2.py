import pickle, sys
from fractions import Fraction as Fr
from trunc import jac
from lll import lll
out=pickle.load(open('p3data.pkl','rb'))
q=lambda m,p: ((pow(m,p-1,p*p)-1)//p)%p
def run(name,labels):
    d={p:v for p,v in out[name].items() if v is not None and p>13}
    ps=sorted(d)
    def feat(l,p):
        ch,m=l; s=1
        for c in ch: s*=jac(c%p,p)
        return (s*(1 if m is None else q(m,p)))%p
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
    if best and max(map(abs,best[:n]))<5000:
        w=best[:n]; print(name,len(ps),"primes:",{str(l):Fr(c,w[-1]) for l,c in zip(labels,w[:-1]) if c})
    else: print(name,len(ps),"primes: no small relation", best and max(map(abs,best[:n])))
C=lambda chs,ms: [(ch,m) for ch in chs for m in [None]+ms]
run('m13',C([(),(-3,)],[2,3]))
run('r15',C([(),(5,)],[2,3,5]))
run('one',C([(),(5,)],[2,3,5]))
run('q14',C([(),(2,)],[2,3]))
run('s1',C([(-39,),(13,)],[3,11,13]))
run('s2',C([(-2,),(5,)],[2,3,5]))
