import sys,runpy,io,contextlib
sys.argv=['lam01b.py',sys.argv[1],sys.argv[2]]
with contextlib.redirect_stdout(io.StringIO()): G=runpy.run_path('lam01b.py')
p=G['p'];N=G['N'];mul=G['mul'];P=G['P'];pS=G['pS'];Zi=G['Zi'];W1=G['W1'];Cof=G['Cof'];idet=G['idet']
Lp=N-p-5
def vmin(v0,v1,v2):
    res=[]
    for j in range(3):
        s=[(a+b+c)%P for a,b,c in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
        ph=mul(s,idet)[:Lp]
        # valuation relative to scale pS^6
        vals=[]
        for x in ph:
            if x==0: continue
            v=0
            while x%p==0: x//=p; v+=1
            vals.append(v)
        S6=0; t=pS**6
        while t%p==0: t//=p; S6+=1
        res.append(min(vals)-S6 if vals else None)
    return res
zero=[0]*N
ZH=[(x*pS)%P for x in W1]
v0=[(x*pS*pS)%P for x in Zi]
print(p,"min valuation of alpha entries:",vmin(zero,v0,[(2*p*y)%P for y in ZH]))
print(p,"min valuation of beta entries:",vmin(zero,zero,v0))
