import numpy as np, sys
from numpy.polynomial import polynomial as Pn
def sing_fibres(x,z):
    out=[]
    for s in (1/np.sqrt(z), -1/np.sqrt(z)):
        # B=s/(1+A)-1 ; B^2 (A^2-x) - x A^2 = 0 ; multiply by (1+A)^2:
        # (s-1-A)^2 (A^2-x) - x A^2 (1+A)^2 = 0
        t1=Pn.polymul(Pn.polymul([s-1,-1],[s-1,-1]),[-x,0,1])
        t2=Pn.polymul([0,0,x],Pn.polymul([1,1],[1,1]))
        poly=Pn.polysub(t1,t2)
        for A in Pn.polyroots(poly):
            w=A*A/x-1
            out.append((w,A))
    return out
def nodes(x,z,w):
    a=np.sqrt(complex(x*(1+w))); b=np.sqrt(complex(x*(1+1/w)))
    vals=[(1+e1*a)*(1+e2*b) for e1 in (1,-1) for e2 in (1,-1)]
    return sum(1 for v in vals if abs(v*v*z-1)<1e-8)
for (x,z,name) in ((1/11,1/9,'CM1'),(1/18,1/16,'CM2'),(1/7,1/13,'generic'),(1/11,1/10,'generic2')):
    ws=sing_fibres(x,z)
    uniq=[]
    for w,A in ws:
        if not any(abs(w-u)<1e-7 for u in uniq): uniq.append(w)
    print(name, "singular fibres:",len(uniq))
    for w in uniq: print("   w=",np.round(w,8)," nodes:",nodes(x,z,w))
