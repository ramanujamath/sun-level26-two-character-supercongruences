# check smoothness of the toric closure of z*Lambda_x=1 along facet orbits and edge curves
import itertools, sys
from fractions import Fraction as Fr
from math import gcd
from hw2 import g_poly
x=Fr(1,int(sys.argv[1])); z=Fr(int(sys.argv[2]),int(sys.argv[3]))
g=g_poly(x); pts=list(g)
f={q:-z*c for q,c in g.items()}; f[(0,0,0)]=f.get((0,0,0),0)+1
def dot(a,b): return sum(i*j for i,j in zip(a,b))
def det3(M): return (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])+M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
facets=set()
for a,b,c in itertools.combinations(pts,3):
    n=[(b[1]-a[1])*(c[2]-a[2])-(b[2]-a[2])*(c[1]-a[1]),(b[2]-a[2])*(c[0]-a[0])-(b[0]-a[0])*(c[2]-a[2]),(b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])]
    if not any(n): continue
    G=gcd(gcd(abs(n[0]),abs(n[1])),abs(n[2])); n=[t//G for t in n]; d=dot(n,a)
    vals=[dot(n,q) for q in pts]
    if d<0: n=[-t for t in n]; d=-d; vals=[-v for v in vals]
    if d>0 and all(v<=d for v in vals): facets.add(tuple(n))
facets=sorted(facets)
# edges and their 2-cones
print("edges: points, cone smooth?")
for n1,n2 in itertools.combinations(facets,2):
    on=[q for q in pts if dot(n1,q)==1 and dot(n2,q)==1]
    if len(on)>=2:
        minors=[n1[i]*n2[j]-n1[j]*n2[i] for i,j in ((0,1),(0,2),(1,2))]
        G=gcd(gcd(abs(minors[0]),abs(minors[1])),abs(minors[2]))
        print(" ",sorted(on),"smooth" if G==1 else f"NON-smooth (index {G})")
# facets: brute force singular points of closure on facet orbits over F_p
def complete(n):
    for r1 in itertools.product(range(-1,2),repeat=3):
        for r2 in itertools.product(range(-1,2),repeat=3):
            M=[list(r1),list(r2),[-t for t in n]]
            if abs(det3(M))==1: return M
for p in (101,103,107,109,113,127):
    found=[]
    for n in facets:
        A=complete(n)
        loc={}
        for q,c in f.items():
            k=(dot(A[0],q),dot(A[1],q),dot(A[2],q)+1)
            loc[k]=c.numerator*pow(c.denominator,-1,p)%p
        F0={(k[0],k[1]):c for k,c in loc.items() if k[2]==0}
        F1={(k[0],k[1]):c for k,c in loc.items() if k[2]==1}
        for a in range(1,p):
            for b in range(1,p):
                ev=lambda P,da=0,db=0: sum(c*(k[0] if da else 1)*(k[1] if db else 1)*pow(a,k[0],p)*pow(b,k[1],p) for k,c in P.items())%p
                if ev(F0)==0 and ev(F0,1)==0 and ev(F0,0,1)==0 and ev(F1)==0: found.append((n,a,b))
    print(f"p={p}: singular points of the closure on facet orbits: {found}")
