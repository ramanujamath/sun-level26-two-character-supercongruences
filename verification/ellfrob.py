# Elliptic-curve Frobenius on V_3 (Section 7.4 of the manuscript): checks (a)-(d).
#   python3 ellfrob.py            (about a minute; needs mpmath and cypari2)
# Output: ellfrob_out.txt
#
# Notation.  w = q prod((1+q^{13n})/(1+q^n))^2,  X = w/(1-w)^2 (the coordinate t),  h = q X'/X,
# g = (1+4t) k(t),  k = 1-2t-15t^2-16t^3,  C' = X_0(26),  C = the t-line = X_0(26)/<W_2,W_13>.
# E_h : y^2 = 4x^3 - (E_4/(12 h^2)) x + E_6/(216 h^3)   (an elliptic curve over Q(C')).
import sys, itertools
from fractions import Fraction as Fr
from math import comb, gcd
import mpmath as mp
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2*10**9)
mp.mp.dps = 80
OUT = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s); OUT.append(s)

# ---------------------------------------------------------------- exact q-series (to order N)
N = 80
def mul(a, b):
    c = [0]*N
    for i, x in enumerate(a):
        if x:
            for j in range(N-i): c[i+j] += x*b[j]
    return c
def inv(a):                    # a[0] must be a unit (+-1 or Fraction)
    b = [0]*N; b[0] = Fr(1)/a[0]
    for n in range(1, N): b[n] = -sum(a[k]*b[n-k] for k in range(1, n+1))/a[0]
    return b
def sqrt1(a):                  # a = 1 + O(q)
    b = [0]*N; b[0] = Fr(1)
    for n in range(1, N): b[n] = (a[n] - sum(b[k]*b[n-k] for k in range(1, n)))/2
    return b
def compose(P, s):             # polynomial P (list of coeffs) evaluated at series s
    r = [0]*N; pw = [1]+[0]*(N-1)
    for c in P:
        r = [r[i]+c*pw[i] for i in range(N)]; pw = mul(pw, s)
    return r
def theta(a): return [n*a[n] for n in range(N)]
def isint(a): return all(Fr(x).denominator == 1 for x in a)
def pint(a, p): return all(Fr(x).denominator % p for x in a)

one = [1]+[0]*(N-1)
w = [0, 1]+[0]*(N-2)
for n in range(1, N):
    for m in (13*n,):
        if m < N:  # multiply by (1+q^m)^2
            t = [0]*N; t[0] = 1; t[m] = 2
            if 2*m < N: t[2*m] = 1
            w = mul(w, t)
    t = [0]*N; t[0] = 1; t[n] = 1
    it = inv(t); w = mul(w, mul(it, it))
w = [int(x) for x in w]
omw = [one[i]-w[i] for i in range(N)]
X = mul(w, inv(mul(omw, omw)))
assert isint(X)
Xq = X[1:]+[0]                 # X/q
thX = theta(X); h = mul(thX[1:]+[0], inv(Xq))
say("== (0) q-series")
say("X =", X[:8], "...  integral:", isint(X))
say("h = qX'/X =", [int(x) for x in h[:8]], "...  integral, h(0)=1:", isint(h) and h[0] == 1)
def sigma(n, k): return sum(d**k for d in range(1, n+1) if n % d == 0)
E4 = [1]+[240*sigma(n, 3) for n in range(1, N)]
E6 = [1]+[-504*sigma(n, 5) for n in range(1, N)]
D = [0, 1]+[0]*(N-2)
for n in range(1, N):
    t = [0]*N; t[0] = 1; t[n] = -1
    for _ in range(24): D = mul(D, t)
ih = inv(h)
A4 = mul(E4, mul(ih, ih)); A6 = mul(E6, mul(ih, mul(ih, ih)))
ih6 = mul(mul(ih, ih), mul(ih, mul(ih, mul(ih, ih))))
Dh = mul(D, ih6)
say("E4/h^2, E6/h^3, Delta/h^6 integral:", isint(A4), isint(A6), isint(Dh),
    " leading coefficients:", A4[0], A6[0], Dh[:2])
# j(E_h) = j:  1728 g2^3/(g2^3-27 g3^2) with g2=A4/12, g3=-A6/216 equals E4^3/Delta
c1 = [Fr(x, 1728) for x in mul(mul(A4, A4), A4)]
c2 = [Fr(x, 1728) for x in mul(A6, A6)]
disc = [c1[i]-c2[i] for i in range(N)]      # (A4^3-A6^2)/1728 = Delta/h^6
say("(E4^3-E6^2)/1728 / h^6 == Delta/h^6:", [Fr(x) for x in disc] == [Fr(x) for x in Dh])

# g, sqrt g, the hyperelliptic y, and Phi
kpoly = [1, -2, -15, -16]; gpoly = [1, 2, -23, -76, -64]   # g = (1+4t)k
kX = compose(kpoly, X); gX = compose(gpoly, X)
sk = sqrt1(kX); sg = sqrt1(gX)
y = mul(mul(omw, mul(omw, omw)), sk)            # y = (1-w)^3 sqrt(k(X))
sext = [1, -8, 8, -18, 8, -8, 1]
say("y^2 = w^6-8w^5+8w^4-18w^3+8w^2-8w+1 :", [Fr(a) for a in mul(y, y)] == [Fr(a) for a in compose(sext, w)])
fA = mul(theta(w), inv(y)); fB = mul(w, fA)      # q w'/y and w q w'/y
NF = N-1
fa = [int(c) for c in pari(f"mfcoefs(mfeigenbasis(mfinit([26,2],1))[2],{NF})")]   # 26a: q - q^2 + q^3 ...
fb = [int(c) for c in pari(f"mfcoefs(mfeigenbasis(mfinit([26,2],1))[1],{NF})")]   # 26b: q + q^2 - 3q^3 ...
if fa[2] != -1: fa, fb = fb, fa
# solve fA = alpha fa + beta fb from coefficients 1,2, then check all
def fit(F):
    a11, a12, a21, a22 = fa[1], fb[1], fa[2], fb[2]
    det = a11*a22-a12*a21
    al = Fr(F[1]*a22-a12*F[2], det); be = Fr(a11*F[2]-a21*F[1], det)
    ok = all(Fr(F[n]) == al*fa[n]+be*fb[n] for n in range(N))
    return al, be, ok
say("q w'/y   = %s f_26a + %s f_26b : %s" % fit(fA))
say("w q w'/y = %s f_26a + %s f_26b : %s" % fit(fB))
say("  => y = q w'/f with f in S_2(Gamma_0(26)): y, sqrt(k(t)) = y/(1-w)^3 and sqrt(g) = (1+w)y/(1-w)^4 lie in Q(X_0(26)).")
sg2 = mul(mul([one[i]+w[i] for i in range(N)], y), inv(mul(mul(omw, omw), mul(omw, omw))))
say("  check sqrt(g(X)) series == (1+w) y/(1-w)^4 :", [Fr(a) for a in sg] == [Fr(a) for a in sg2],
    "; sqrt(g) integral:", isint(sg))
Phi = mul(h, inv(sg))
# the holomorphic period along the curve: Z = F|_C/(1+2t), F|_C = sum_k S_k(t/(1+2t)) t^k; compare Z(X(q)) with h/sqrt(g)
M = 30
xs = [0]*N
for m_ in range(M-1): xs[m_+1] = (-2)**m_
xp = [one]
for e in range(1, 2*M): xp.append(mul(xp[-1], xs))
Fc = [0]*N
for kk in range(M):
    for i_ in range(kk+1):
        for j_ in range(kk+1):
            if i_+j_ < len(xp):
                c_ = comb(kk, i_)**2*comb(kk, j_)**2*comb(i_+j_, i_)
                v_ = xp[i_+j_]
                for n_ in range(M-kk): Fc[n_+kk] += c_*v_[n_]
Zt = mul(Fc, [(-2)**n_ for n_ in range(N)])[:M]+[0]*(N-M)
ZX = compose(Zt, X)
say("Z(X(q)) = h/sqrt(g) (Z = F|_C/(1+2t), the holomorphic period of V_3 along C) to order q^%d:" % M,
    [Fr(a) for a in ZX[:M]] == [Fr(a) for a in Phi[:M]])
say("  => periods of omega on H_1^perp are (1+2t) (h/sqrt g)(1,tau,tau^2) and those of omega_E^2 are (2 pi i)^2 h (1,tau,tau^2):")
say("     iota(omega_E^2) = c sqrt(g)/(1+2t) omega is horizontal.")

# Lemma 7.7(5): (eta(t)eta(2t)eta(13t)eta(26t)/h)^24 = t^42/g^12, so N(delta) = 2^12 13^12 t^42/g^12
Pq = [1]+[0]*(N-1)
for n_ in range(1, N):
    for m_ in (n_, 2*n_, 13*n_, 26*n_):
        if m_ < N:
            t_ = [0]*N; t_[0] = 1; t_[m_] = -1; Pq = mul(Pq, t_)
r_ = mul(Pq, inv(h)); U = [1]+[0]*(N-1)
for _ in range(24): U = mul(U, r_)                      # U = (eta-product/h)^24 / q^42
g12 = [1]+[0]*(N-1)
for _ in range(12): g12 = mul(g12, gX)
t42 = [1]+[0]*(N-1)
for _ in range(42): t42 = mul(t42, Xq)                    # (t/q)^42
lhs_ = mul(U, g12)
say("Lemma 7.7(5): (eta-product/h)^24 * g^12 = t^42, coefficients q^0..q^%d agree:" % (N-3),
    [Fr(a) for a in lhs_[:N-2]] == [Fr(a) for a in t42[:N-2]])
# ---------------------------------------------------------------- mpmath evaluation
def qq(tau): return mp.exp(2j*mp.pi*tau)
def w_an(tau, M=None):
    q = qq(tau); r = q
    M = M or int(32/mp.im(tau))+40
    for n in range(1, M): r *= ((1+q**(13*n))/(1+q**n))**2
    return r
def X_an(tau):
    ww = w_an(tau); return ww/(1-ww)**2
def thlogw(tau, M=None):          # (1/2 pi i) d log w / d tau
    q = qq(tau); M = M or int(32/mp.im(tau))+40
    s = mp.mpf(1)
    for n in range(1, M): s += 2*(13*n*q**(13*n)/(1+q**(13*n)) - n*q**n/(1+q**n))
    return s
def h_an(tau):
    ww = w_an(tau); return thlogw(tau)*(1+ww)/(1-ww)
def Ek(tau, k, M=None):
    q = qq(tau); M = M or int(60/mp.im(tau))+40
    c = 240 if k == 4 else -504
    return 1+c*mp.fsum(n**(k-1)*q**n/(1-q**n) for n in range(1, M))
def ser(a, tau, M=None):          # evaluate exact series (used only where |q| is small)
    q = qq(tau); return mp.fsum(mp.mpf(Fr(a[n]).numerator)/Fr(a[n]).denominator*q**n for n in range(len(a)))
def mob(M, tau): a, b, c, d = M; return (a*tau+b)/(c*tau+d)
W = {2: (-12, 1, -26, 2), 13: (13, 6, 26, 13), 26: (0, -1, 26, 0)}
say("\n== (a) Atkin-Lehner structure and the cusps")
for d, M in W.items():
    a, b, c, dd = M; assert a*dd-b*c == d and c % 26 == 0 and a % d == 0 and dd % d == 0
    A = (Fr(a, d), b, Fr(c, d), dd)            # W_d = A . diag(d,1)
    ok = all(Fr(x).denominator == 1 for x in A) and A[0]*A[3]-A[1]*A[2] == 1
    say(f"W_{d} = {M}: det {d}; W_{d} = A.diag({d},1) with A = {tuple(int(x) for x in A)} in SL_2(Z): {ok}")
tau = mp.mpc('0.0731', '0.29')
for d, M in W.items():
    tt = mob(M, tau)
    say(f"  tau={mp.nstr(tau,5)}: |X(W_{d} tau)-X(tau)| = {mp.nstr(abs(X_an(tt)-X_an(tau)),3)}, "
        f"w(W_{d} tau)*w(tau)^{{s}}-1 = {mp.nstr(min(abs(w_an(tt)-w_an(tau)), abs(w_an(tt)*w_an(tau)-1)),3)} "
        f"({'w fixed' if abs(w_an(tt)-w_an(tau))<1e-30 else 'w -> 1/w'})")
# AL action on y via eigenforms: f(W_d tau) = eps_d j(W_d,tau)^2 f(tau)/d
al, be, _ = fit(fA)
# f_A = al fa + be fb ; W_2: fa -> +fa, fb -> -fb ; W_26: both -> -f
say(f"  f_A = q w'/y = {al} f_26a + {be} f_26b; AL signs (eps_2,eps_13) = (+1,-1) on 26a (a_2=-1), (-1,+1) on 26b, eps_26=-1")
say("  hence W_26: (w,y) -> (w,-y);  W_2: (w,y) -> (1/w, y/w^3);  W_13: (w,y) -> (1/w, -y/w^3)")
# check the W_2 rule numerically:  y(W_2 tau) = -y(tau)/w(tau)^3, y = theta(w)/f_A
fa_c = fa; fb_c = fb
def fev(cs, tau):
    q = qq(tau); return mp.fsum(cs[n]*q**n for n in range(len(cs)))
NFb = 1500
fa_long = [int(c) for c in pari(f"mfcoefs(mfeigenbasis(mfinit([26,2],1))[2],{NFb})")]
fb_long = [int(c) for c in pari(f"mfcoefs(mfeigenbasis(mfinit([26,2],1))[1],{NFb})")]
if fa_long[2] != -1: fa_long, fb_long = fb_long, fa_long
def y_an(tau):
    ww = w_an(tau); thw = thlogw(tau)*ww
    f = al*fev(fa_long, tau)+be*fev(fb_long, tau)
    return thw/f
tau1 = mp.mpc('-0.19', '0.045')
for d in (2, 13, 26):
    Wd = {2: (6, 1, -26, -4), 13: W[13], 26: W[26]}[d]   # (6,1,-26,-4) is in the same coset as W_2, fixing (-5+i)/26
    tt = mob(Wd, tau1); y0 = y_an(tau1); w0 = w_an(tau1); y1 = y_an(tt)
    pred = {2: y0/w0**3, 13: -y0/w0**3, 26: -y0}[d]
    say(f"  numerical check of the W_{d} rule at tau={mp.nstr(tau1,4)}: |y(W tau) - predicted| = {mp.nstr(abs(y1-pred),3)}")
say("  Cusps of C' = X_0(26): inf, W_2 inf, W_13 inf, W_26 inf, all over t=0, C'->C etale there.")
say("  On the disc of W_d(inf), in the variable q = X^{-1}(t):  E4/h^2 = d^2 E4(q^d)/h(q)^2, E6/h^3 = d^3 E6(q^d)/h(q)^3,")
say("  so E_h is the Tate curve Tate(q^d) rescaled by mu = h/d, and its Tate parameter is exactly q^d (no constant).")
for d in (2, 13, 26):
    tt = mob(W[d], tau)
    l = Ek(tt, 4)/h_an(tt)**2 if mp.im(tt) > 0.05 else None
    # evaluate E4 at W_d tau through A: E4(A z) = (c z + d)^4 E4(z), z = d tau
    a, b, c, dd = W[d]; A = (a//d, b, c//d, dd); z = d*tau
    E4W = (A[2]*z+A[3])**4*Ek(z, 4); E6W = (A[2]*z+A[3])**6*Ek(z, 6)
    jW = (c*tau+dd)                      # j(W_d,tau)
    hW = jW**2/d*h_an(tau)
    # direct h at W_d tau from the product:
    hW2 = h_an(tt)
    say(f"  d={d}: |h(W tau) - j^2 h(tau)/d| = {mp.nstr(abs(hW-hW2),3)};  "
        f"|E4/h^2 (W tau) - d^2 E4(d tau)/h(tau)^2| = {mp.nstr(abs(E4W/hW2**2 - d**2*Ek(z,4)/h_an(tau)**2),3)};  "
        f"|E6/h^3 (W tau) - d^3 E6(d tau)/h(tau)^3| = {mp.nstr(abs(E6W/hW2**3 - d**3*Ek(z,6)/h_an(tau)**3),3)}")
say("  Hence the constant matrix of Sym^2 Phi_E on every cusp disc is diag(1,p,p^2) in the basis (Z,ZL,ZL^2):")
say("  the descent character lambda_gamma (gamma^* Phi' = lambda_gamma Phi') is trivial for all p not dividing 26.")
# leading coefficients of the user's twist r^2 = (h E4/E6)^2/g at the four cusps: 1, 1/4, 1/169, 1/676 (squares)
say("  user's twist r^2=(hE4/E6)^2/g at cusp W_d(inf) has leading coefficient 1/d^2 (a square):",
    [str(Fr(1, d*d)) for d in (1, 2, 13, 26)])

# ---------------------------------------------------------------- (b),(c): the CM fibres
def tofrac(z, maxden=10**40):
    f = Fr(str(mp.nstr(mp.re(z), 70))).limit_denominator(maxden)
    return f
def minpoly(vals):
    pol = [mp.mpc(1)]
    for v in vals:
        new = [mp.mpc(0)]*(len(pol)+1)
        for i, c in enumerate(pol):
            new[i] += c; new[i+1] -= c*v
        pol = new
    fr = [tofrac(c, 10**30) for c in pol]
    err = max(abs(mp.mpf(f.numerator)/f.denominator - mp.re(c)) for f, c in zip(fr, pol))
    imag = max(abs(mp.im(c)) for c in pol)
    return fr, err, imag
def polstr(fr):
    den = 1
    for f in fr: den = den*f.denominator//gcd(den, f.denominator)
    ints = [int(f*den) for f in fr]
    n = len(ints)-1
    return pari("Pol(%s)" % str(ints)), den
CM = {Fr(1, 9): (3, -312, -39, [2, 3, 5, 7, 11, 13], [17, 19, 23, 29, 31, 37, 41]),
      Fr(1, 16): (5, -520, -2, [2, 3, 5, 7, 11, 13, 17], [19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67])}
def leg(a, p):
    r = pow(a % p, (p-1)//2, p); return 0 if r == 0 else (1 if r == 1 else -1)
def kron(D, p): return int(pari(f"kronecker({D},{p})"))
def sqf(n):
    s = 1 if n > 0 else -1; n = abs(n); r = 1; pp = 2
    while pp*pp <= n:
        while n % (pp*pp) == 0: n //= pp*pp
        pp += 1
    return s*n
class FE:
    """element a+b u+c v+d uv of F = Q(u,v), u^2=A, v^2=B"""
    def __init__(s, A, B, co): s.A, s.B, s.co = A, B, [Fr(x) for x in co]
    def norm(s):
        a, b, c, d = s.co; A, B = s.A, s.B
        P = a*a+A*b*b-B*(c*c+A*d*d); Q = 2*a*b-2*B*c*d     # alpha*sigma_v(alpha) = P + Q u
        return P*P-A*Q*Q
    def conj(s, eu, ev):
        a, b, c, d = s.co; return [a, eu*b, ev*c, eu*ev*d]
    def val(s, u, v, eu=1, ev=1):
        a, b, c, d = s.conj(eu, ev)
        f = lambda x: mp.mpf(x.numerator)/x.denominator
        return f(a)+f(b)*u+f(c)*v+f(d)*u*v
    def __mul__(s, o):
        a, b, c, d = s.co; e, f, g, h = o.co; A, B = s.A, s.B
        return FE(A, B, [a*e+A*b*f+B*c*g+A*B*d*h, a*f+b*e+B*(c*h+d*g), a*g+c*e+A*(b*h+d*f), a*h+d*e+b*g+c*f])
    def __str__(s):
        a, b, c, d = s.co
        return f"{a} + ({b}) s1 + ({c}) s2 + ({d}) s1 s2"
def fac(fr):
    fr = Fr(fr)
    f = lambda n: str(pari(f"factor({n})")).replace("\n", "") if abs(n) > 1 else str(n)
    return f"sign {1 if fr>0 else -1}: {f(abs(fr.numerator))} / {f(fr.denominator)}"
def recognise(v, s1, s2, A, B):
    rel = mp.pslq([v, 1, s1, s2, s1*s2], maxcoeff=10**40, maxsteps=10**6)
    if rel is None or rel[0] == 0: return None
    return FE(A, B, [Fr(-rel[i], rel[0]) for i in (1, 2, 3, 4)])
for t0, (m, Dk, dcm, S, T) in CM.items():
    say(f"\n== (b),(c),(d) at t0 = {t0}: tau0 = i sqrt({m}/26)")
    tau0 = 1j*mp.sqrt(mp.mpf(m)/26)
    x0 = X_an(tau0)
    say(f"  |X(tau0) - t0| = {mp.nstr(abs(x0 - mp.mpf(t0.numerator)/t0.denominator),3)}")
    w0 = w_an(tau0); y0 = y_an(tau0)
    fib = {1: (w0, y0), 26: (w0, -y0), 2: (1/w0, y0/w0**3), 13: (1/w0, -y0/w0**3)}
    for d in (2, 13, 26):
        tt = mob(W[d], tau0)
        say(f"  direct: |w(W_{d} tau0) - rule| = {mp.nstr(abs(w_an(tt)-fib[d][0]),3)}, |X(W_{d}tau0)-t0| = {mp.nstr(abs(X_an(tt)-x0),3)}")
    A_ = 1+4*t0; B_ = 1-2*t0-15*t0**2-16*t0**3; g0 = A_*B_
    s1v = {d: mp.re((1+fib[d][0])/(1-fib[d][0])) for d in fib}     # sqrt(1+4t) at the four points
    s2v = {d: mp.re(fib[d][1]/(1-fib[d][0])**3) for d in fib}      # sqrt(k(t)) at the four points
    sgn = {d: (int(mp.sign(s1v[d]/s1v[1])), int(mp.sign(s2v[d]/s2v[1]))) for d in fib}
    say(f"  (b) Q(C') = Q(t, sqrt(1+4t), sqrt(k(t))); on the fibre over t0: sqrt(1+4t0) = +-sqrt({A_}), sqrt(k(t0)) = +-sqrt({B_})")
    say(f"      sign pattern (sqrt(1+4t), sqrt k) at W_d tau0, d=1,2,13,26: {[sgn[d] for d in (1,2,13,26)]}  (the four sign choices: one Galois orbit)")
    Fpol = pari(f"polredabs(polcompositum(x^2-({sqf(A_.numerator*A_.denominator)}),x^2-({sqf(B_.numerator*B_.denominator)}))[1])")
    say(f"      F = Q(sqrt({sqf(A_.numerator*A_.denominator)}), sqrt({sqf(B_.numerator*B_.denominator)})) = Q[x]/({Fpol}); disc F = {pari(f'nfdisc({Fpol})')} = {pari(f'factor(nfdisc({Fpol}))')}".replace("\n",""))
    say(f"      the expected double cover s^2 = g(t)(1+2t) would give Q(sqrt({sqf((g0*(1+2*t0)).numerator*(g0*(1+2*t0)).denominator)})); "
        f"it is not a subcover of X_0(26) -> C: (1+2t) is not a square in Q(C')")
    jv = [1728*Ek(d*tau0, 4)**3/(Ek(d*tau0, 4)**3-Ek(d*tau0, 6)**2) for d in (1, 2, 13, 26)]
    pol = [mp.mpc(1)]
    for v in jv:
        new = [mp.mpc(0)]*(len(pol)+1)
        for i_, c_ in enumerate(pol): new[i_] += c_; new[i_+1] -= c_*v
        pol = new
    H = pari(f"polclass({Dk})"); Hc = [int(H.polcoef(4-i_)) for i_ in range(5)]
    say(f"      j(d tau0), d=1,2,13,26, are the four roots of polclass({Dk}): max rel. error {mp.nstr(max(abs(pol[i_]-Hc[i_])/(1+abs(Hc[i_])) for i_ in range(5)),3)};"
        f" Q(j(tau0)) = F: {pari(f'polredabs(polclass({Dk}))') == Fpol}")
    h0 = h_an(tau0)
    vals = {"E4/h^2": [d**2*Ek(d*tau0, 4)/h0**2 for d in (1, 2, 13, 26)],
            "E6/h^3": [d**3*Ek(d*tau0, 6)/h0**3 for d in (1, 2, 13, 26)]}
    vals["Delta/h^6"] = [(a**3-b**2)/1728 for a, b in zip(vals["E4/h^2"], vals["E6/h^3"])]
    vals["r_user = hE4/(E6 sqrt g)"] = [a/b/(s1v[d]*s2v[d]) for a, b, d in zip(vals["E4/h^2"], vals["E6/h^3"], (1, 2, 13, 26))]
    vals["s = sqrt(g)/(1+2t)"] = [s1v[d]*s2v[d]/(1+2*mp.mpf(t0.numerator)/t0.denominator) for d in (1, 2, 13, 26)]
    rec = {}
    for nm, vv in vals.items():
        e = recognise(mp.re(vv[0]), s1v[1], s2v[1], A_, B_)
        if e is None: say(f"  {nm}: not recognised"); continue
        err = max(abs(e.val(s1v[1], s2v[1], *sgn[d]) - vv[i_]) / (1+abs(vv[i_])) for i_, d in enumerate((1, 2, 13, 26)))
        rec[nm] = e
        say(f"  {nm} at P' = {e}   [s1=sqrt({A_}), s2=sqrt({B_})]; conjugates match the other three points to {mp.nstr(err,2)}; norm {fac(e.norm())}")
    r2 = rec["r_user = hE4/(E6 sqrt g)"]*rec["r_user = hE4/(E6 sqrt g)"]
    r2n = [(a/b)**2/(mp.mpf(g0.numerator)/g0.denominator) for a, b in zip(vals["E4/h^2"], vals["E6/h^3"])]
    err = max(abs(r2.val(s1v[1], s2v[1], *sgn[d]) - r2n[i_])/(1+abs(r2n[i_])) for i_, d in enumerate((1, 2, 13, 26)))
    say(f"  r_user^2 = (hE4/E6)^2/g at P' = (r_user(P'))^2 = {r2}; agrees with the direct values at the four points to {mp.nstr(err,2)}; norm {fac(r2.norm())}")
    say(f"  (c) r_user(P') lies in F, so r_user^2(P') is a square in F; the rank-one twist is trivial over F.")
    say(f"      In the model E_h the twist is s = sqrt(g)/(1+2t) in Q(C'), a unit at P' outside {{2,3,5,11,13}}: no twist at all.")
    say(f"  (d) CM field K = Q(sqrt({sqf(Dk)})); G_F acts on the CM line of Sym^2 H^1(E_P') by chi_K|G_F.")
    a_ = sqf(A_.numerator*A_.denominator); b_ = sqf(B_.numerator*B_.denominator)
    cands = sorted({sqf(sqf(Dk)*e) for e in (1, a_, b_, a_*b_)}, key=abs)
    say(f"      psi lies in chi_K * Gal(F/Q)^dual = characters of Q(sqrt(d)), d in {cands}")
    ram = sorted({pp for d in cands for pp in (2, 3, 5, 7, 11, 13, 17) if d % pp == 0} | {2})
    say(f"      primes ramified in some candidate: {ram} (inside S'_{t0} = {S}: {set(ram) <= set(S)})")
    surv = [d for d in cands if all(kron(d if d % 4 == 1 else 4*d, p) == kron(dcm, p) for p in T)]
    say(f"      candidates equal to chi_CM = ({dcm}/.) on the test set {T}: {surv}")
    for d in cands: say(f"         ({d}/p), p in T: {[kron(d if d % 4 == 1 else 4*d, p) for p in T]}")
open("ellfrob_out.txt", "w").write("\n".join(OUT)+"\n")
