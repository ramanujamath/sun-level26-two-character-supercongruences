import pickle
from fractions import Fraction as Fr
from trunc import jac
from lll import lll
from bern import genB
out=pickle.load(open('p3data.pkl','rb'))
q=lambda m,p: ((pow(m,p-1,p*p)-1)//p)%p
def run(name,labels,pmax=140):
    d={p:v for p,v in out[name].items() if v is not None and 13<p<pmax}
    ps=sorted(d)
    def feat(l,p):
        kind=l[0]
        if kind=='chi': 
            s=1
            for c in l[1]: s*=jac(c%p,p)
            return s%p
        if kind=='q': return q(l[1],p)
        if kind=='B2': return genB(p-2,l[1],p)
        if kind=='B1': return genB(p-1,l[1],p)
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
        w=best[:n]; print(name,len(ps),"primes:",{str(l):Fr(c,w[-1]) for l,c in zip(labels,w[:-1]) if c},flush=True)
    else: print(name,len(ps),"primes: none",flush=True)
#run('s1',[('chi',(-39,)),('chi',(13,)),('B2',-39),('B1',13),('q',3)])
#run('s2',[('chi',(-2,)),('chi',(5,)),('B2',-2),('B1',5),('q',2)])
#run('r15',[('chi',()),('chi',(5,)),('B1',5),('q',5),('q',3)])
#run('one',[('chi',()),('chi',(5,)),('B1',5),('q',5),('q',3)])
#run('q14',[('chi',()),('chi',(2,)),('B1',2),('q',2),('q',3)])
