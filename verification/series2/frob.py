import pickle, sys
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); DZ=int(sys.argv[2])
xn,xd,coef=pickle.load(open('../pf_1_18.pkl','rb'))
O=4; Dg=8
def P(i,s): return sum(coef[(i,e)]*s**e for e in range(O+1))
# eps-series (degree<=2) helpers
E=3
def emul(a,b): return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(E)]
def einv(a):
    r=[Fr(0)]*E; r[0]=1/a[0]
    for k in range(1,E): r[k]=-sum(a[i]*r[k-i] for i in range(1,k+1))/a[0]
    return r
def Ppoly_eps(i,n):  # P_i(n+eps) as eps-series
    out=[Fr(0)]*E
    for e in range(O+1):
        c=coef[(i,e)]
        for k in range(min(e,E-1)+1): out[k]+=c*comb(e,k)*Fr(n)**(e-k)
    return out
N=DZ+2
c=[[Fr(1),Fr(0),Fr(0)]]
for n in range(1,N):
    s=[Fr(0)]*E
    for i in range(1,min(Dg,n)+1):
        t=emul(Ppoly_eps(i,n-i),c[n-i]); s=[a+b for a,b in zip(s,t)]
    den=Ppoly_eps(0,n)
    if n==1:
        # den = (1+eps)^3 * eps : remove eps factor from both
        assert den[0]==0 and s[0]==0
        s=s[1:]+[Fr(0)]; den=den[1:]+[Fr(0)]
        # recompute den exactly to degree E: (1+eps)^3 = 1+3e+3e^2
        den=[Fr(1),Fr(3),Fr(3)]
        # s needs degree up to E-1 after shift: recompute numerator to one more order
        num=[Fr(0)]*(E+1)
        for i in range(1,min(Dg,n)+1):
            pe=[Fr(0)]*(E+1)
            for e in range(O+1):
                for k in range(min(e,E)+1): pe[k]+=coef[(i,e)]*comb(e,k)*Fr(n-i)**(e-k)
            # times c[n-i] (degree<=2, here c[0]=[1,0,0])
            for a in range(E+1):
                for b_ in range(E):
                    if a+b_<=E: num[a+b_]+=pe[a]*c[n-i][b_]
        s=num[1:E+1]
    c.append([-v for v in emul(s,einv(den))])
G=[[c[n][j] for n in range(N)] for j in range(3)]
# exponent-1 solution
h=[Fr(0),Fr(1)]
for n in range(2,N):
    h.append(-sum(P(i,n-i)*h[n-i] for i in range(1,min(Dg,n)+1))/P(0,n))
b=[Fr(int(v)) for v in pickle.load(open('b11.pkl','rb'))[:N]] if False else None
# true F coefficients b_n = S_n(1/11)*121^n
def Sx(n,x): return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*x**(i+j) for i in range(n+1) for j in range(n+1))
F=[Sx(n,Fr(1,18))*324**n for n in range(N)]
lam=(F[1]-G[0][1])/h[1]
print("F = G0 + lam*H with lam =",lam, " check n=2..5:",[F[n]-(G[0][n]+lam*h[n]) for n in range(2,6)])
pickle.dump((G,h,F,lam),open(f'frobdata_{N}.pkl','wb'))
