import pickle, itertools
from fractions import Fraction as Fr
from trunc import jac
from util import crtfit
out=pickle.load(open('p3data.pkl','rb'))
chars={'s1':(-39,13),'s2':(-2,5),'m13':(-3,),'r15':(5,),'q14':(2,),'one':(5,)}
q=lambda m,p: ((pow(m,p-1,p*p)-1)//p)%p
ms=[2,3,5,7,11,13,17,29]
bs=sorted({Fr(a,b) for a in range(-60,61) for b in (1,2,3,4,6,8,9,12,13,16,24,26,27,36,39,52,78) })
def classes(name,d):
    cs=chars[name]
    keys=list(itertools.product((1,-1),repeat=len(cs)))
    return {k:[(p,v) for p,v in d.items() if v is not None and tuple(jac(c%p,p) for c in cs)==k] for k in keys}
for name,d in out.items():
    res={}
    for k,data in classes(name,d).items():
        if len(data)<5: continue
        found=None
        # constant only
        (a,b),M=crtfit(data)
        if abs(a)<10**4 and abs(b)<10**4: found=('const',Fr(a,b))
        if not found:
            for m in ms:
                for bb in bs:
                    vals=[(p,(v-bb.numerator*pow(bb.denominator,-1,p)*q(m,p))%p) for p,v in data if bb.denominator%p and m%p]
                    (a,b_),M=crtfit(vals)
                    if abs(a)<10**3 and abs(b_)<10**3: found=(f'a + b q_p({m})',Fr(a,b_),bb); break
                if found: break
        res[k]=found
    print(name,chars[name],res,flush=True)
