import itertools
from fractions import Fraction as Fr
# monomials of Lambda=(1+u)(1+v)(1+x/u+x w/u)(1+x/v+x/(v w)) in (u,v,w)
f1=[(0,0,0),(1,0,0)]; f2=[(0,0,0),(0,1,0)]
f3=[(0,0,0),(-1,0,0),(-1,0,1)]; f4=[(0,0,0),(0,-1,0),(0,-1,-1)]
mons=set()
for a in itertools.product(f1,f2,f3,f4):
    mons.add(tuple(sum(c) for c in zip(*a)))
mons=sorted(mons); print(len(mons),"monomials")
# facets: brute-force planes through 3 points with all points on one side
def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
dot=lambda a,b: sum(x*y for x,y in zip(a,b))
facets=set()
for A,B,C in itertools.combinations(mons,3):
    n=cross(sub(B,A),sub(C,A))
    if n==(0,0,0): continue
    h=dot(n,A); vals=[dot(n,m)-h for m in mons]
    if all(v<=0 for v in vals) or all(v>=0 for v in vals):
        if all(v>=0 for v in vals): n=tuple(-x for x in n); h=-h
        from math import gcd
        g=gcd(gcd(abs(n[0]),abs(n[1])),gcd(abs(n[2]),abs(h)))
        facets.add((tuple(x//g for x in n),h//g))
print("facets (n, h) with n.m<=h:",sorted(facets))
print("reflexive (all h=1 after primitive normal)?", all(h==1 for n,h in facets))
# interior lattice points
from math import gcd
interior=[p for p in itertools.product(range(-3,4),repeat=3) if all(dot(n,p)<h for n,h in facets)]
print("interior points:",interior)
