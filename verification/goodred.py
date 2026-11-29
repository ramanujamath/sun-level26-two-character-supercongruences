# Proposition 7.1 (good reduction of the CM fibres) and the character step of Theorem B.
# Pure Python (fractions).  Uses upoly.py.
#  1. Builds the Weierstrass model Y^2 = X^3 + a4(w) X + a6(w) of the fibration (u,v,w) -> w at
#     (x,z) = (1/11,1/9) and (1/18,1/16): E_w is the double cover of P^1_u given by the discriminant in v,
#     D(u) = (zP(w+x+xw) - uw)^2 - 4 z^2 x w(1+w) P^2,  P = (1+u)(u+x+xw);  a4 = -27 lam^4 I,  a6 = -27 lam^6 J.
#  2. Prints deg a4, deg a6, the squarefree factorisation of Disc = 4a4^3+27a6^2, and the primes dividing
#     the constant c, lc(a4), disc(R), Res(a4,R), lc(R), where R is the radical of Disc.
#  3. Checks #E_w(F_p) = #Jac(F_p) at sample w (validates the Jacobian formula).
#  4. Checks that every nontrivial quadratic character unramified outside S' is -1 somewhere on the test set.
from fractions import Fraction as Fr
from math import lcm, gcd
import itertools
from upoly import *

def badd(A,B):
    R=dict(A)
    for k,v in B.items(): R[k]=add(R.get(k,[]),v)
    return {k:v for k,v in R.items() if v}
def bmul(A,B):
    R={}
    for i,a in A.items():
        for j,b in B.items(): R[i+j]=add(R.get(i+j,[]),mul(a,b))
    return {k:v for k,v in R.items() if v}
def bs(c,A): return {k:smul(c,v) for k,v in A.items()}

def model(x,z):
    P=bmul({0:[1],1:[1]},{1:[1],0:[x,x]})
    L=badd(bmul(bs(z,P),{0:[x,1+x]}),{1:[0,-1]})
    D=badd(bmul(L,L),bs(-4*z*z*x,bmul(bmul(P,P),{0:[0,1,1]})))
    a,b,c,d,e=[D.get(k,[]) for k in (4,3,2,1,0)]
    I=add(add(smul(12,mul(a,e)),smul(-3,mul(b,d))),mul(c,c))
    J=add(add(add(smul(72,mul(mul(a,c),e)),smul(9,mul(mul(b,c),d))),
              add(smul(-27,mul(a,mul(d,d))),smul(-27,mul(e,mul(b,b))))),smul(-2,pw(c,3)))
    a4=smul(-27,I); a6=smul(-27,J)
    L_=1
    for cc in a4+a6: L_=lcm(L_,Fr(cc).denominator)
    lam=1
    for q in factorint(L_):
        k=0
        while not (all((Fr(cc)*(lam*q**k)**4).denominator%q for cc in a4) and
                   all((Fr(cc)*(lam*q**k)**6).denominator%q for cc in a6)): k+=1
        lam*=q**k
    return D,[Fr(cc)*lam**4 for cc in a4],[Fr(cc)*lam**6 for cc in a6]

def leg(a,p):
    a%=p
    return 0 if a==0 else (1 if pow(a,(p-1)//2,p)==1 else -1)
def ev(poly,x,p):
    r=0
    for c in reversed(poly): r=(r*x+c)%p
    return r

def primes_of(*nums):
    s=set()
    for n in nums:
        n=Fr(n); s|=set(factorint(n.numerator)); s|=set(factorint(n.denominator))
    return s

cases=[("t0=1/9",Fr(1,11),Fr(1,9),{2,3,5,7,11,13},[17,19,23,29,31,37,41]),
       ("t0=1/16",Fr(1,18),Fr(1,16),{2,3,5,7,11,13,17},[19,23,29,31,37,41,43,47,53,59,61,67])]
for name,x,z,Sp,T in cases:
    D,a4,a6=model(x,z)
    Dl=add(smul(4,pw(a4,3)),smul(27,mul(a6,a6)))
    sq=squarefree(Dl)
    R=[1]; prod=[1]
    for m,f in sq: R=mul(R,f); prod=mul(prod,pw(f,m))
    c=Fr(Dl[-1])/prod[-1]
    assert divmod_(Dl,smul(c,prod))[1]==[]
    print(name,": deg a4 =",deg(a4),", deg a6 =",deg(a6),", deg Disc =",deg(Dl),"(so ord_inf Disc =",24-deg(Dl),")")
    for m,f in sq: print("   Disc factor, multiplicity",m,":",f)
    assert all(Fr(cc).denominator==1 for cc in a4+a6)
    B=primes_of(c,a4[-1],a4[0],disc(R),resultant(a4,R),R[-1])|{2,3}
    print("   primes where the configuration can change:",sorted(B))
    assert B==Sp
    # Jacobian check
    mism=0; tested=0
    for p in [23,29,31,37]:
        A4=modp(a4,p); A6=modp(a6,p); Dm={k:modp(v,p) for k,v in D.items()}
        for w in range(1,15):
            q=[ev(Dm.get(k,[]),w,p) for k in range(5)]
            Aw=ev(A4,w,p); Bw=ev(A6,w,p)
            if (4*Aw**3+27*Bw*Bw)%p==0 or q[4]==0: continue
            quart=sum(1+leg(sum(q[k]*pow(u,k,p) for k in range(5)),p) for u in range(p))+1+leg(q[4],p)
            weier=1+sum(1+leg(X**3+Aw*X+Bw,p) for X in range(p))
            tested+=1; mism+=(quart!=weier)
    print("   Jacobian check: %d fibres, %d mismatches"%(tested,mism)); assert mism==0
    ds=[]
    S=sorted(Sp)
    for r in range(len(S)+1):
        for cc in itertools.combinations(S,r):
            m=1
            for q in cc: m*=q
            ds+=[m,-m]
    ds=[d for d in ds if d!=1]
    unc=[d for d in ds if not any(leg(d,p)==-1 for p in T)]
    print("   test set",T,": %d characters, uncovered:"%len(ds),unc); assert not unc
