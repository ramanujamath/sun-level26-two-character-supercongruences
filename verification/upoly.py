from fractions import Fraction as Fr
from math import gcd
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def add(a,b):
    n=max(len(a),len(b)); return trim([(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)])
def neg(a): return [-c for c in a]
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    if not a or not b: return []
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return trim(r)
def smul(c,a): return trim([c*x for x in a])
def pw(a,n):
    r=[1]
    for _ in range(n): r=mul(r,a)
    return r
def divmod_(a,b):
    a=[Fr(x) for x in a]; q=[Fr(0)]*max(len(a)-len(b)+1,1)
    while len(a)>=len(b) and a:
        c=a[-1]/b[-1]; k=len(a)-len(b); q[k]=c
        for i,y in enumerate(b): a[i+k]-=c*y
        a=trim(a)
    return trim(q),a
def pgcd(a,b):
    a=trim(a); b=trim(b)
    while b: a,b=b,divmod_(a,b)[1]
    return [Fr(x)/a[-1] for x in a] if a else a
def deriv(a): return trim([i*a[i] for i in range(1,len(a))])
def deg(a): return len(trim(a))-1
def primitive(a):
    from math import lcm
    a=[Fr(x) for x in a]; L=1
    for x in a: L=lcm(L,x.denominator)
    b=[int(x*L) for x in a]; g=0
    for x in b: g=gcd(g,x)
    return [x//g for x in b]
def squarefree(a):
    """return list of (multiplicity, primitive integer poly)"""
    res=[]; a=[Fr(x) for x in trim(a)]
    k=1
    g=pgcd(a,deriv(a)); w_=divmod_(a,g)[0] if g else a
    while deg(w_)>0:
        y=pgcd(w_,g); z=divmod_(w_,y)[0]
        if deg(z)>0: res.append((k,primitive(z)))
        k+=1; w_=y; g=divmod_(g,y)[0]
    return res
def resultant(a,b):
    # via Sylvester determinant over Fractions
    a=[Fr(x) for x in trim(a)]; b=[Fr(x) for x in trim(b)]
    m=deg(a); n=deg(b); N=m+n
    M=[]
    for i in range(n): M.append([Fr(0)]*i+a[::-1]+[Fr(0)]*(N-m-1-i))
    for i in range(m): M.append([Fr(0)]*i+b[::-1]+[Fr(0)]*(N-n-1-i))
    return det(M)
def det(M):
    M=[r[:] for r in M]; n=len(M); d=Fr(1)
    for c in range(n):
        p=next((r for r in range(c,n) if M[r][c]!=0),None)
        if p is None: return Fr(0)
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d*=M[c][c]
        for r in range(c+1,n):
            f=M[r][c]/M[c][c]
            if f:
                for k in range(c,n): M[r][k]-=f*M[c][k]
    return d
def disc(a): return resultant(a,deriv(a))
def evalp(a,x):
    r=0
    for c in reversed(a): r=r*x+c
    return r
# mod p
def modp(a,p): return trim([int(Fr(c).numerator*pow(Fr(c).denominator,-1,p))%p for c in a])
def factorint(n):
    n=abs(int(n)); f={}; d=2
    while d*d<=n:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
