# polynomial form: (1+2t)^{2p} * [ (1-t)T1 - t T0 - t(1+t)/(1+2t) Tx ] == -p t (1+4t)^{(p-1)/2} (1+2t)^{2p}  mod p^2 in Z[t]
import sys
from math import comb
def padd(a,b,M):
    n=max(len(a),len(b)); return [((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%M for i in range(n)]
def pmul(a,b,M):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%M
    return r
def ppow(a,e,M):
    r=[1]
    for _ in range(e): r=pmul(r,a,M)
    return r
for p in map(int,sys.argv[1:]):
    M=p*p; E=2*p
    one2t=[1,2]; pw=[ppow(one2t,e,M) for e in range(E+1)]
    tk=lambda k:[0]*k+[1]
    LHS=[0]
    for k in range(p):
        for i in range(k+1):
            for j in range(k+1):
                c=comb(k,i)**2*comb(k,j)**2*comb(i+j,i)%M; s=i+j
                # S term: c x^s t^k = c t^{s+k} (1+2t)^{-s}; times (1+2t)^E -> c t^{s+k}(1+2t)^{E-s}
                base=pmul(tk(s+k),pw[E-s],M)
                # (1-t) k * base - t * base
                term=padd(pmul([k%M,(-k)%M],base,M),pmul([0,M-1],base,M),M)
                term=pmul(term,[c],M)
                LHS=padd(LHS,term,M)
                if s>0:
                    # - t(1+t)/(1+2t) * c s x^{s-1} t^k (1+2t)^E = - c s t^{s+k}(1+t)(1+2t)^{E-s}
                    b2=pmul(pmul(tk(s+k),[1,1],M),pw[E-s],M)
                    LHS=padd(LHS,pmul(b2,[(-c*s)%M],M),M)
    RHS=pmul(pmul(tk(1),ppow([1,4],(p-1)//2,M),M),pw[E],M); RHS=[(-p*x)%M for x in RHS]
    D=padd(LHS,[(-x)%M for x in RHS],M)
    nz=[i for i,x in enumerate(D) if x]
    print(p,"polynomial identity mod p^2 holds:",not nz, "(nonzero coeff degrees:",nz[:5],")")
    bad=0; tot=0
    for tv in range(M):
        if (1+2*tv)%p==0: continue
        tot+=1
        val=sum(c*pow(tv,i,M) for i,c in enumerate(D))%M
        if val: bad+=1
    print("   as a function on Z/p^2 (1+2t unit):",bad,"nonzero of",tot)
