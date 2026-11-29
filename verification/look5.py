from trunc import S, primes, jac
from look3 import crtfit
from look2 import get
d2=get(1365,181,18,16,{2,3,13},230,2)
Ds=(-1,2,-2,3,-3,6,-6,13,-13,26,-26,39,-39,78,-78)
found=0
for i,c1 in enumerate(Ds):
  for c2 in Ds[i+1:]:
    res={}
    ok=True
    for s1 in (1,-1):
      for s2 in (1,-1):
        qs=[p for p in d2 if p>3 and jac(c1%p,p)==s1 and jac(c2%p,p)==s2]
        if len(qs)<5: ok=False;break
        (a,b),M=crtfit([(p,(d2[p]//p)%p) for p in qs])
        if abs(a*b)>10**9: ok=False;break
        res[(s1,s2)]=(a,b,len(qs))
      if not ok:break
    if ok: print(c1,c2,res); found+=1
print(found)
