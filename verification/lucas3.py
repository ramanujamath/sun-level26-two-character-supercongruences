# check closed forms of the mod p^2 binomial congruence (carry-free and borrow cases)
from math import comb
from lucas2 import C
def Hm(n,p): return sum(pow(k,-1,p) for k in range(1,n+1))%p
bad=0
for p in [5,7,11,13]:
  for N in range(p*p):
    for K in range(N+1):
      a,b=divmod(N,p); c,d=divmod(K,p); v=comb(N,K)%(p*p)
      if d<=b:
        pred=C(a,c)*C(b,d)*(1+p*(a*Hm(b,p)-c*Hm(d,p)-(a-c)*Hm(b-d,p)))
      else:
        f=(-1)**(d-b-1)*pow(d*comb(d-1,b),-1,p)
        pred=p*(a-c)*C(a,c)*f
      if (v-pred)%(p*p): bad+=1
print("closed-form failures:",bad)
