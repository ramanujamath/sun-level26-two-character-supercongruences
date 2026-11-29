# U_n via recursion  x U_n = (1-2x)U_{n-1} - ((n-1)(1-3x)-x) S_{n-1} + x(1-x) S'_{n-1};  test U_p == p (1-4x^2)^{(p-1)/2} mod p^2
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
def S(n,M):
    c=[0]*(2*n+1)
    for i in range(n+1):
        for j in range(n+1): c[i+j]=(c[i+j]+comb(n,i)**2*comb(n,j)**2*comb(i+j,i))%M
    return c
for p in map(int,sys.argv[1:]):
    M=p**3  # work mod p^3 to keep exact division by x safe (exact over Z anyway)
    U=[0]
    for n in range(1,p+1):
        Sn=S(n-1,M); dS=[k*Sn[k]%M for k in range(1,len(Sn))] or [0]
        num=padd(pmul([1,-2%M],U,M), pmul([(-(n-1))%M,(3*(n-1)+1)%M],Sn,M),M)
        num=padd(num, pmul([0,1,M-1],dS,M),M)
        assert num[0]%M==0, (p,n,num[0])
        U=num[1:]
    M2=p*p
    target=[0]*(p)
    for m in range((p-1)//2+1): target[2*m]=(p*comb((p-1)//2,m)*(-4)**m)%M2
    D=padd([u%M2 for u in U],[(-x)%M2 for x in target],M2)
    print(p,"U_p == p(1-4x^2)^((p-1)/2) mod p^2:",all(d==0 for d in D), " U_p mod p^3 /p^2 nonzero?", any((u%(p**3))//(p*p) for u in U))
