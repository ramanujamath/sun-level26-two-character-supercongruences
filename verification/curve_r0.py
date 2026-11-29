import sys,runpy,io,contextlib,os
from math import comb
from fractions import Fraction as Fr
pp,NN=sys.argv[1],sys.argv[2]
sys.argv=['curvecong.py',pp,NN]
with contextlib.redirect_stdout(io.StringIO()): G=runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)),'curvecong.py'))
p=G['p'];N=G['N'];mul=G['mul'];inv=G['inv'];P=G['P'];phi=G['phi'];T0=G['T0'];xp=G['xp']
p2=p*p
H=[Fr(0)]
for k in range(1,3*p): H.append(H[-1]+Fr(1,k))
def md(fr): return (fr.numerator*pow(fr.denominator,-1,P))%P
one=[1]+[0]*(N-1); tt=[0,1]+[0]*(N-2)
Ap=[0]*N; Bp=[0]*N; tn=one
for n in range(p):
    a_=[0]*N; b_=[0]*N
    for i in range(n+1):
        for j in range(n+1):
            c=comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
            al=md(c*(4*H[n]-2*H[n-i]-2*H[n-j])); ga=md(c*(2*H[i+j]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])/2)
            a_=[(x+al*y)%P for x,y in zip(a_,xp[i+j])]; b_=[(x+ga*y)%P for x,y in zip(b_,xp[i+j])]
    Ap=[(x+y)%P for x,y in zip(Ap,mul(a_,tn))]; Bp=[(x+y)%P for x,y in zip(Bp,mul(b_,tn))]
    tn=mul(tn,tt)
# delta = log((1+2t)^p/(1+2t^p)) mod p^2 via log series of u = ratio-1 (u in pt Z[[t]])
r=[1]
for _ in range(p): r=[ (a+2*b) for a,b in zip(r+[0],[0]+r)]
r=r+[0]*(N-len(r)); s2=[0]*N; s2[0]=1; s2[p]=2
u=mul(r[:N],inv(s2)); u[0]=(u[0]-1)%P
delta=[0]*N; pw=one
for k in range(1,6):
    pw=mul(pw,u)
    if k%p==0: continue
    c=Fr((-1)**(k+1),k)
    delta=[(d+md(c)*x)%P for d,x in zip(delta,pw)]
assert all(x%p==0 for x in delta)
def at_tp(f):  # rational f given as series -> substitute t^p
    g=[0]*N
    for k in range((N-1)//p+1): g[k*p]=f[k]
    return g
V=[1,1,1]+[0]*(N-3); iV2=inv([2,2,2]+[0]*(N-3))
beta=mul(tt,iV2); betap=[(-x)%P for x in mul(mul(tt,[1,2]+[0]*(N-3)),iV2)]
alpha=mul(mul([1,1]+[0]*(N-2),[1,2]+[0]*(N-2)),iV2); alphap=mul(mul([1,-1]+[0]*(N-2),[1,2]+[0]*(N-2)),iV2)
c2=[(p*b-d*f)%P for b,d,f in zip(Bp,delta,mul(delta,T0))] if False else [(p*b)%P for b in Bp]
c2=[(x-y)%P for x,y in zip(c2,mul(delta,T0))]
pA=[(p*x)%P for x in Ap]
R0=[(a+b+c)%p2 for a,b,c in zip(T0,mul(pA,at_tp(beta)),mul(c2,at_tp(betap)))]
R1=[(b+c)%p2 for b,c in zip(mul(pA,at_tp(alpha)),mul(c2,at_tp(alphap)))]
L=N-p-5
print(p,"R0 - T0 mod p^2 nonzero:",[k for k in range(L) if (R0[k]-T0[k])%p2][:5])
print(p,"R0 - phi0:",[k for k in range(L) if (R0[k]-phi[0][k])%p2][:5]," R1 - phi1:",[k for k in range(L) if (R1[k]-phi[1][k])%p2][:5])
