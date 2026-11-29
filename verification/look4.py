from trunc import S, primes, jac
from look3 import crtfit
from look2 import get
import itertools
d2=get(1365,181,18,16,{2,3,13},150,3)
Ds=(1,-1,2,-2,3,-3,6,-6,13,-13,26,-26,39,-39,78,-78)
# classify by character chi in Ds: fit c on each class
for chi in Ds:
  for D in Ds:
    res=[]
    for cls in (1,-1):
        qs=[p for p in d2 if p>3 and jac(chi%p,p)==cls]
        vals=[(p,((d2[p]//p)%p)*jac(D%p,p)%p) for p in qs]
        (a,b),M=crtfit(vals); res.append((a,b) if abs(a*b)<10**10 else None)
    if all(res): print("split by",chi,"D",D,res)
