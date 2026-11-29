# partial sums of the curve identity terms as rational functions in t
from fractions import Fraction as Fr
from math import comb
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return r
def ppow(a,e):
    r=[1]
    for _ in range(e): r=pmul(r,a)
    return r
def trim(a):
    a=a[:]
    while len(a)>1 and a[-1]==0: a.pop()
    return a
NMAX=8; E=2*NMAX
P=[0]
for n in range(NMAX):
    k=n
    for i in range(k+1):
        for j in range(k+1):
            c=comb(k,i)**2*comb(k,j)**2*comb(i+j,i); s=i+j
            base=pmul([0]*(s+k)+[1],ppow([1,2],E-s))
            term=padd(pmul([k,-k],base),pmul([0,-1],base)); P=padd(P,[c*x for x in term])
            if s>0:
                P=padd(P,[-c*s*x for x in pmul(pmul([0]*(s+k)+[1],[1,1]),ppow([1,2],E-s))])
    Pn=trim(P)   # = (1+2t)^E * partial sum up to n
    # divide by (1+2t)^(E-2n-?) as far as possible and by t^(n+1)
    q=Pn; m=0
    while True:
        # divide by (1+2t)
        r=q[:]; out=[0]*(len(r)-1)
        for d in range(len(r)-1,0,-1):
            out[d-1]=Fr(r[d],2); r[d-1]-=out[d-1]
        if r[0]==0 and len(q)>1: q=trim(out); m+=1
        else: break
    v=next(i for i,x in enumerate(q) if x)
    print(f"n={n+1}: partial sum = t^{v} (1+2t)^{-(E-m)} * poly deg {len(q)-1-v}; first coeffs:",[str(x) for x in q[v:v+6]])
print("---- U_n(x)")
from fractions import Fraction as Fr
def Scoef(n):
    c=[0]*(2*n+1)
    for i in range(n+1):
        for j in range(n+1): c[i+j]+=comb(n,i)**2*comb(n,j)**2*comb(i+j,i)
    return c
P=[0]; Us={}
for n in range(NMAX):
    k=n
    for i in range(k+1):
        for j in range(k+1):
            c=comb(k,i)**2*comb(k,j)**2*comb(i+j,i); s=i+j
            base=pmul([0]*(s+k)+[1],ppow([1,2],E-s))
            term=padd(pmul([k,-k],base),pmul([0,-1],base)); P=padd(P,[c*x for x in term])
            if s>0: P=padd(P,[-c*s*x for x in pmul(pmul([0]*(s+k)+[1],[1,1]),ppow([1,2],E-s))])
    N=n+1
    # R_N = P/(1+2t)^E ; U(x) = -R_N / t^N with t=x/(1-2x): evaluate U at sample x rationals and interpolate
    xs=[Fr(1,q) for q in range(3,3+2*N+2)]
    vals=[]
    for xv in xs:
        tv=xv/(1-2*xv)
        Pv=sum(Fr(c)*tv**i for i,c in enumerate(P))/(1+2*tv)**E
        vals.append(-Pv/tv**N)
    # interpolate polynomial of degree <= 2N-1
    m=len(xs); A=[[xv**j for j in range(m)]+[v] for xv,v in zip(xs,vals)]
    for c in range(m):
        pr=next(r for r in range(c,m) if A[r][c]!=0); A[c],A[pr]=A[pr],A[c]
        pv=A[c][c]; A[c]=[x/pv for x in A[c]]
        for r in range(m):
            if r!=c: f=A[r][c]; A[r]=[x-f*y for x,y in zip(A[r],A[c])]
    U=[A[i][m] for i in range(m)]
    while U and U[-1]==0: U.pop()
    Us[N]=U
    print(N,"U:",[str(x) for x in U]); print("  S_N:",Scoef(N)," S_{N-1}:",Scoef(N-1))
