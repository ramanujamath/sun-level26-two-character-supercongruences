# Beukers-Vlasenko higher Hasse-Witt determinants hw(1), hw(2) for f = 1 - z*Lambda_x at the CM point
import sys
from fractions import Fraction as Fr
from collections import defaultdict
def pmul(A,B,M):
    C=defaultdict(int)
    for a,x in A.items():
        for b,y in B.items():
            C[(a[0]+b[0],a[1]+b[1],a[2]+b[2])]+=x*y
    return {k:v%M for k,v in C.items() if v%M}
def g_poly(x):  # Lambda_x as dict, rational coefficients
    P={(0,0,0):Fr(1)}
    facs=[{(0,0,0):Fr(1),(1,0,0):Fr(1)},{(0,0,0):Fr(1),(0,1,0):Fr(1)},
          {(0,0,0):Fr(1),(-1,0,0):x,(-1,0,1):x},{(0,0,0):Fr(1),(0,-1,0):x,(0,-1,-1):x}]
    for f_ in facs:
        C=defaultdict(Fr)
        for a,u in P.items():
            for b,v in f_.items(): C[(a[0]+b[0],a[1]+b[1],a[2]+b[2])]+=u*v
        P={k:v for k,v in C.items() if v}
    return P
def red(q,M): return q.numerator*pow(q.denominator,-1,M)%M
def powr(A,e,M):
    R={(0,0,0):1}
    for _ in range(e): R=pmul(R,A,M)
    return R
def det_mod(Mx,M,p):
    # determinant over Z/M via fraction-free? use valuation-aware Gaussian elimination over Z_p (M=p^N)
    n=len(Mx); A=[r[:] for r in Mx]; d=1; sh=0
    for c in range(n):
        # pivot with minimal valuation
        best=None
        for r in range(c,n):
            if A[r][c]%M:
                v=0; y=A[r][c]
                while y%p==0: y//=p; v+=1
                if best is None or v<best[0]: best=(v,r)
        if best is None: return 0,None
        v,r=best
        if r!=c: A[c],A[r]=A[r],A[c]; d=-d
        piv=A[c][c]; u=piv//p**v; sh+=v; d=d*u%M
        ui=pow(u,-1,M)
        for r2 in range(c+1,n):
            if A[r2][c]%M:
                # A[r2][c] divisible by p^v (minimal valuation pivot)
                fac=(A[r2][c]//p**v)*ui%M
                A[r2]=[(a-fac*b)%M for a,b in zip(A[r2],A[c])]
    return sh,d
def run(p,x,z0,N=30):
    M=p**N
    g=g_poly(x); gm={k:red(v,M) for k,v in g.items()}
    pts=sorted(set(g)|{(0,0,0)})
    zm=red(z0,M); zs=pow(zm,p,M)
    f={k:(-zm*v)%M for k,v in gm.items()}; f[(0,0,0)]=(f.get((0,0,0),0)+1)%M
    fs={(p*k[0],p*k[1],p*k[2]):(-zs*v)%M for k,v in gm.items()}; fs[(0,0,0)]=(fs.get((0,0,0),0)+1)%M
    fp2=powr(f,p-2,M)
    fp=pmul(fp2,f,M); hw1=fp.get((0,0,0),0)
    F2s=pmul(fp2,{k:(2*v)%M for k,v in fs.items()},M)
    fpp=pmul(fp,f,M)  # f^p
    tg=[(p*v[0]-u[0],p*v[1]-u[1],p*v[2]-u[2]) for u in pts for v in pts]
    F2={}
    for m in set(tg):
        s_=F2s.get(m,0)
        for a,c in fp2.items():
            y=fpp.get((m[0]-a[0],m[1]-a[1],m[2]-a[2]))
            if y: s_-=c*y
        F2[m]=s_%M
    HW=[[F2.get((p*v[0]-u[0],p*v[1]-u[1],p*v[2]-u[2]),0) for v in pts] for u in pts]
    sh,d=det_mod(HW,M,p)
    v1=0; y=hw1
    while y and y%p==0: y//=p; v1+=1
    return len(pts),v1,sh
if __name__=="__main__":
    x=Fr(1,int(sys.argv[1])); z0=Fr(1,int(sys.argv[2]))
    for p in map(int,sys.argv[3:]):
        n,v1,sh=run(p,x,z0)
        print(f"p={p}: #pts={n}, v_p(hw1)={v1}, v_p(det HW(2))={sh}  (B-V need {n-1}), hw(2) unit: {sh==n-1}",flush=True)
