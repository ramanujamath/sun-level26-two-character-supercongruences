# high-precision monodromy via Taylor stepping in fixed-point complex big-int arithmetic
import pickle, sys, math, cmath
from fractions import Fraction as Fr
from decimal import Decimal as D, getcontext
from math import comb
P=330; S=1<<P            # fixed point scale (~99 digits)
getcontext().prec=120
class C:
    __slots__=('r','i')
    def __init__(s,r,i=0): s.r=r; s.i=i
    def __add__(a,b): return C(a.r+b.r,a.i+b.i)
    def __sub__(a,b): return C(a.r-b.r,a.i-b.i)
    def __neg__(a): return C(-a.r,-a.i)
    def __mul__(a,b):
        if isinstance(b,int): return C(a.r*b,a.i*b)
        return C((a.r*b.r-a.i*b.i)>>P,(a.r*b.i+a.i*b.r)>>P)
    def div(a,b):
        n=b.r*b.r+b.i*b.i
        return C(((a.r*b.r+a.i*b.i)<<P)//n,((a.i*b.r-a.r*b.i)<<P)//n)
    def idiv(a,k): return C(a.r//k if a.r>=0 else -((-a.r)//k), a.i//k if a.i>=0 else -((-a.i)//k))
    def c(s): return complex(s.r/S,s.i/S)
def fx(x):  # Fraction/int/Decimal/float -> fixed
    if isinstance(x,Fr): return (x.numerator<<P)//x.denominator if x>=0 else -(((-x.numerator)<<P)//x.denominator)
    if isinstance(x,D): return int((x*D(S)).to_integral_value())
    return int(round(x*S))
def cfx(z):
    if not isinstance(z,C) and z==(1/1089+0j): return C(fx(Fr(1,1089)),0)
    return C(fx(z.real) if not isinstance(z,C) else z.r, fx(z.imag) if not isinstance(z,C) else z.i)
ONE=C(S,0)
xn,xd,coef=pickle.load(open('pf_1_11.pkl','rb'))
def S2(n,k):
    if n==k: return 1
    if k==0 or k>n: return 0
    return k*S2(n-1,k)+S2(n-1,k-1)
# A_k(Z) = sum_m Acoef[k][m] Z^m, exact Fractions
Acoef=[[Fr(0)]*13 for _ in range(5)]
for (i,e),c in coef.items():
    if e==0: Acoef[0][i]+=Fr(c)
    for k in range(1,e+1): Acoef[k][i+k]+=Fr(c)*S2(e,k)
Afx=[[C(fx(Acoef[k][m]),0) for m in range(13)] for k in range(5)]
def shift_coeffs(a):
    # a_{k,m} = coefficient of t^m in A_k(a+t)
    pw=[ONE]
    for _ in range(13): pw.append(pw[-1]*a)
    out=[]
    for k in range(5):
        row=[]
        for m in range(13):
            s=C(0,0)
            for n in range(m,13):
                if Acoef[k][n]: s=s+Afx[k][n]*pw[n-m]*comb(n,m)
            row.append(s)
        out.append(row)
    return out
NT=int(sys.argv[1]) if len(sys.argv)>1 else 110
HDIV=float(sys.argv[3]) if len(sys.argv)>3 else 4
def step(a,h,states):
    ac=shift_coeffs(a)
    hp=[ONE]
    for _ in range(20): hp.append(hp[-1]*h)
    # b_{k,m} = a_{k,m} h^{m+4-k}
    bc=[[ac[k][m]*hp[m+4-k] for m in range(13)] for k in range(5)]
    inv4=ONE.div(bc[4][0])
    hinv=ONE.div(h); hinvp=[ONE]
    for _ in range(4): hinvp.append(hinvp[-1]*hinv)
    new=[]
    for st in states:
        y=[st[0],st[1]*h,(st[2]*hp[2]).idiv(2),(st[3]*hp[3]).idiv(6)]
        for N in range(0,NT):
            s=C(0,0)
            for k in range(5):
                for m in range(13):
                    if (k==4 and m==0): continue
                    j=N-m+k
                    if N-m<0 or j>=len(y): continue
                    cf=bc[k][m]
                    if cf.r==0 and cf.i==0: continue
                    ff=1
                    for t in range(N-m+1,N-m+k+1): ff*=t
                    s=s+cf*y[j]*ff
            ff=(N+1)*(N+2)*(N+3)*(N+4)
            y.append((-(s*inv4)).idiv(ff))
        vals=[]
        for d in range(4):
            v=C(0,0)
            for n in range(d,len(y)):
                ff=1
                for t in range(n-d+1,n+1): ff*=t
                v=v+y[n]*ff
            vals.append(v*hinvp[d])
        new.append(vals)
    return new
sing=[0.0019964000135927213,0.007438016528925635+0.00522690522341881j,0.007438016528925635-0.00522690522341881j,0.07634531618820577,0.10463352,-0.01739122,0.01129007,0.002121]
import numpy as np
xs=np.roots([float(Acoef[4][m]) for m in range(12,-1,-1)]); sing=[complex(s) for s in xs if abs(s)>1e-12]
def dist(z): return min([abs(z-s) for s in sing]+[abs(z)])
def run(path,states):
    for a,b in zip(path[:-1],path[1:]):
        z=a
        while abs(b-z)>1e-30:
            R=dist(z); hmax=R/HDIV
            if abs(b-z)<=hmax: znew=b
            else: znew=z+(b-z)/abs(b-z)*hmax
            states=step(cfx(z),cfx(znew)-cfx(z),states); z=znew
    return states
# initial data at Z0 from Frobenius series, high precision
G,h,F,lam=pickle.load(open('frobdata_410.pkl','rb'))
Z0=Fr(1,1089)
def ser(c,j): return sum(Fr(a)*Fr(n)**j*Z0**n for n,a in enumerate(c)) if j>0 else sum(Fr(a)*Z0**n for n,a in enumerate(c))
Ld=(D(1)/D(1089)).ln(); L=fx(Ld)
g=[[fx(ser(G[k],j)) for j in range(4)] for k in range(3)]
H=[fx(ser(h,j)) for j in range(4)]
def mulr(a,b): return (a*b)>>P
def logjets(a,power):
    out=[]
    for j in range(4):
        s=0
        for i in range(j+1):
            if i>power: break
            ff=1
            for t in range(i): ff*=(power-t)
            Lp=S
            for _ in range(power-i): Lp=mulr(Lp,L)
            s+=comb(j,i)*ff*mulr(a[j-i],Lp)
        out.append(s)
    return out
Y0=g[0]; Y1=[x+y for x,y in zip(logjets(g[0],1),g[1])]
Y2=[x//2+y+z for x,y,z in zip(logjets(g[0],2),logjets(g[1],1),g[2])]
z0f=fx(Z0)
def jets_to_derivs(t):  # theta-jets -> d/dZ derivatives (fixed point reals)
    Zi=(S<<P)//z0f
    d1=mulr(t[1],Zi); d2=mulr(mulr(t[2]-t[1],Zi),Zi); d3=mulr(mulr(mulr(t[3]-3*t[2]+2*t[1],Zi),Zi),Zi)
    return [C(t[0]),C(d1),C(d2),C(d3)]
basis=[jets_to_derivs(v) for v in (Y0,Y1,Y2,H)]
pickle.dump(basis,open('hp_basis.pkl','wb'))
def circle(c,rho,start,n=24):
    th0=cmath.phase(start-c); return [c+rho*cmath.exp(1j*(th0+2*math.pi*k/n)) for k in range(n+1)]
def loop(way,c,rho):
    path=way+circle(c,rho,way[-1])[1:]+way[::-1][1:]
    return run(path,[list(b) for b in basis])
z0c=1/1089+0j
which=sys.argv[2]
r1,r2,r3,r4=[min(sing,key=lambda s:abs(s-t)) for t in (0.0019964,0.007438+0.005227j,0.007438-0.005227j,0.076345)]
if which=='1':
    rho=0.3*min(abs(r1-s) for s in sing if s!=r1); out=loop([z0c,r1-rho],r1,rho)
elif which=='2':
    rho=0.3*min(abs(r2-s) for s in sing if s!=r2); out=loop([z0c,r2-rho*(r2-z0c)/abs(r2-z0c)],r2,rho)
elif which=='3':
    rho=0.3*min(abs(r3-s) for s in sing if s!=r3); out=loop([z0c,r3-rho*(r3-z0c)/abs(r3-z0c)],r3,rho)
elif which=='4':
    rho=0.3*min(abs(r4-s) for s in sing if s!=r4); out=loop([z0c,0.001+0.012j,r4.real+0.012j,r4+rho*1j],r4,rho)
pickle.dump((out,P),open(f'hp_loop{which}.pkl','wb'))
print("done",which)
