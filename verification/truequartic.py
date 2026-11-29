import pickle, numpy as np, sys
from fractions import Fraction as Fr
from decimal import Decimal as Dm, getcontext
getcontext().prec=80
xn,xd=int(sys.argv[1]),int(sys.argv[2])
_,_,coef=pickle.load(open(f'pf_{xn}_{xd}.pkl','rb'))
s=xd**2
lead=[coef[(i,4)]*Fr(1,s**i) for i in range(9)]   # polynomial in true z
Q3=[coef[(i,3)]*Fr(1,s**i) for i in range(9)]
L=[Dm(c.numerator)/Dm(c.denominator) for c in lead]
def cev(cs,re,im):
    # complex Horner with Decimals
    ar=Dm(0);ai=Dm(0)
    for c in reversed(cs):
        ar,ai=ar*re-ai*im+c, ar*im+ai*re
    return ar,ai
dL=[L[i]*i for i in range(1,9)]
roots=np.roots([float(c) for c in lead[::-1]])
ref=[]
for w in roots:
    re,im=Dm(float(w.real)),Dm(float(w.imag))
    for _ in range(200):
        fr,fi=cev(L,re,im); gr,gi=cev(dL,re,im)
        den=gr*gr+gi*gi
        re-= (fr*gr+fi*gi)/den; im-= (fi*gr-fr*gi)/den
    ref.append((re,im))
# classify true roots by 4th exponent (float check)
Qf=[np.array([float(coef[(i,e)]) for i in range(9)]) for e in range(5)]
ev=lambda c,z: sum(c[i]*z**i for i in range(len(c)))
dev=lambda c,z: sum(i*c[i]*z**(i-1) for i in range(1,len(c)))
true=[]
for (re,im) in ref:
    rho=complex(float(re),float(im))/s
    r4=3-(rho**3*(6*ev(Qf[4],rho)+ev(Qf[3],rho)))/(4*rho**3*ev(Qf[4],rho)+rho**4*dev(Qf[4],rho))
    if abs(r4-0.5)<1e-6: true.append((re,im))
# monic product of (z - root)
poly=[(Dm(1),Dm(0))]
for (re,im) in true:
    new=[(Dm(0),Dm(0))]*(len(poly)+1)
    for i,(a,b) in enumerate(poly):
        new[i+1]=(new[i+1][0]+a,new[i+1][1]+b)
        new[i]=(new[i][0]-(a*re-b*im), new[i][1]-(a*im+b*re))
    poly=new
rat=[Fr(str(a)).limit_denominator(10**25) for a,b in poly]
# verify exact divisibility of lead by rat
num=lead[:]; ok=True
for k in range(4,-1,-1):
    c=num[k+4]/rat[4]
    for i in range(5): num[k+i]-=c*rat[i]
print('exact divisibility:',all(v==0 for v in num))
from math import lcm
Lc=1
for c in rat: Lc=lcm(Lc,c.denominator)
ip=[int(c*Lc) for c in rat]
from math import gcd
g=0
for c in ip: g=gcd(g,c)
ip=[c//g for c in ip]
print('true quartic Delta(z) low->high:',ip)
z0=Fr(int(sys.argv[3]),int(sys.argv[4]))
v=sum(Fr(c)*z0**i for i,c in enumerate(ip))
def fac(n):
    n=abs(n); f={}; d=2
    while d*d<=n and d<10**7:
        while n%d==0: f[d]=f.get(d,0)+1; n//=d
        d+=1
    if n>1: f[n]=f.get(n,0)+1
    return f
print('Delta(z0)=',v,' num',fac(v.numerator),' den',fac(v.denominator))
