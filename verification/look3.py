from look2 import d1, jac, get
def ratrec(a,m):
    r0,r1=m,a%m; s0,s1=0,1
    while 2*r1*r1>m:
        q=r0//r1; r0,r1=r1,r0-q*r1; s0,s1=s1,s0-q*s1
    return (r1,s1)
def crtfit(vals):
    M=1;R=0
    for q,v in vals:
        t=((v-R)*pow(M,-1,q))%q; R+=M*t; M*=q
    return ratrec(R,M), M
qs=[p for p in d1 if p%3==2 and p>5]
for D in (1,-1,2,-2,3,-3,6,-6,13,-13,26,-26,39,-39,78,-78):
    for e in (1,2):
        vals=[(p, pow((d1[p]//p)%p,e,p)*jac(D%p,p)%p) for p in qs]
        (a,b),M=crtfit(vals)
        if abs(a)*abs(b)<10**12: print(D,e,a,b)
print([(p,(d1[p]//p)%p) for p in qs])
