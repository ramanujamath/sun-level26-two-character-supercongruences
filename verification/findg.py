from fractions import Fraction as Fr
import itertools
def sqf(n):
    s=1 if n>0 else -1; n=abs(n); r=1; d=2
    while d*d<=n:
        while n%(d*d)==0: n//=d*d
        if n%d==0: r*=d; n//=d
        d+=1
    return s*r*n
def cls(q): q=Fr(q); return sqf(q.numerator*q.denominator)
F={'-1':lambda x,z:-1,'x':lambda x,z:x,'z':lambda x,z:z}
for a in (1,2,4,8,16):
    for s in (1,-1):
        F[f'1{"+" if s>0 else "-"}{a}x']=lambda x,z,a=a,s=s:1+s*a*x
        F[f'1{"+" if s>0 else "-"}{a}z']=lambda x,z,a=a,s=s:1+s*a*z
F['1-2x-z']=lambda x,z:1-2*x-z
F['(1+z)^2-4x..']=lambda x,z:(1-z)**2-4*x*z
F['1-z(1+2x)^2']=lambda x,z:1-z*(1+2*x)**2
F['1-4z(1+x)']=lambda x,z:1-4*z*(1+x)
F['1-8z']=lambda x,z:1-8*z
F['x-z(1+2x)']=lambda x,z:x*(1+2*z)-z
names=list(F)
P1=(Fr(1,11),Fr(1,9)); P2=(Fr(1,18),Fr(1,16))
hits=[]
for r in (1,2,3):
    for comb in itertools.combinations(names,r):
        v1=Fr(1);v2=Fr(1)
        for n in comb: v1*=F[n](*P1); v2*=F[n](*P2)
        if v1==0 or v2==0: continue
        if cls(v1)==-39 and cls(v2)==-2: hits.append(comb)
print(len(hits)); print(hits[:30])
