import pickle
from fractions import Fraction as Fr
from lll import lll
res=pickle.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'p3_19.pkl'),'rb'))
def leg(a,p):
    a%=p
    return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
q=lambda m,p: ((pow(m,p-1,p*p)-1)//p)%p
import itertools,sys
def run(chs,qs,res):
    labels=[(c,m) for c in chs for m in [None]+qs]
    M=1; cols=[0]*(len(labels)+1)
    for p,D in res:
        vals=[(leg(c,p)*(1 if m is None else q(m,p)))%p for c,m in labels]+[(-D)%p]
        for i,vv in enumerate(vals):
            t=((vv-cols[i])*pow(M,-1,p))%p; cols[i]+=M*t
        M*=p
    n=len(cols); K=10**8
    B=[[1 if i==j else 0 for j in range(n)]+[K*cols[i]] for i in range(n)]+[[0]*n+[K*M]]
    R=lll(B); best=None
    for r in R:
        if r[-1]==0 and r[n-1]!=0 and (best is None or max(map(abs,r[:n]))<max(map(abs,best[:n]))): best=r
    if best:
        w=best[:n]; print(chs,qs,"max",max(map(abs,w)),{f"{c}*q({m})":Fr(x,w[-1]) for (c,m),x in zip(labels,w[:-1]) if x})
run([-39,13],[2,3,11,13],res)
run([-39,13],[2,3,11],res)
run([-39,13],[3,11,13],res)
