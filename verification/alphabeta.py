# verify the mod p^2 bookkeeping: beta == 0 and alpha == A' (mod p), as power series in x
import sys
from math import comb
def run(p,D):
    M=p
    inv=lambda a: pow(a%p,-1,p)
    H=[0]*(2*p+1)
    for k in range(1,2*p+1): H[k]=(H[k-1]+(inv(k) if k%p else 0))%p
    def ser_mul(a,b):
        r=[0]*(D+1)
        for i,x in enumerate(a[:D+1]):
            if x:
                for j,y in enumerate(b[:D+1-i]): r[i+j]=(r[i+j]+x*y)%M
        return r
    def ser_add(*s):
        r=[0]*(D+1)
        for a in s:
            for i,x in enumerate(a[:D+1]): r[i]=(r[i]+x)%M
        return r
    def sc(c,a): return [(c*x)%M for x in a]
    def ser_inv(a):
        r=[0]*(D+1); r[0]=inv(a[0])
        for n in range(1,D+1):
            s=sum(a[k]*r[n-k] for k in range(1,n+1) if k<len(a))%M; r[n]=(-s*r[0])%M
        return r
    X1=[0,1]+[0]*(D-1)
    t=ser_mul(X1,ser_inv([1,M-2]+[0]*(D-1)))        # x/(1-2x)
    tp=[ [1]+[0]*D ]
    for k in range(1,p): tp.append(ser_mul(tp[-1],t))
    def bracket(s0,k0):   # x + (1-x) s0 - (1-3x) k0  as series
        r=[0]*(D+1); r[0]=(s0-k0)%M; r[1]=(1-s0+3*k0)%M; return r
    Fp=[0]*(D+1); Bk=[0]*(D+1); Bi=[0]*(D+1); Bc=[0]*(D+1)
    for k0 in range(p):
        for i0 in range(k0+1):
            for j0 in range(k0+1):
                s0=i0+j0
                if s0>D: continue
                base=[0]*(D+1); base[s0]=1
                mon=ser_mul(base,tp[k0])
                cc=(comb(k0,i0)**2*comb(k0,j0)**2)
                if s0<p:
                    c0=cc*comb(s0,i0)%M
                    if c0==0: continue
                    term=ser_mul(mon,bracket(s0,k0)); term=sc(c0,term)
                    Fp=ser_add(Fp,sc(c0,mon))
                    Bk=ser_add(Bk,sc((4*H[k0]-2*H[k0-i0]-2*H[k0-j0])%M,term))
                    Bi=ser_add(Bi,sc((-3*H[i0]+2*H[k0-i0]+H[s0])%M,term))
                else:
                    b=s0-p; d=i0
                    f=(-1)**(d-b-1)*inv(d*comb(d-1,b))
                    term=ser_mul(mon,bracket(s0,k0)); Bc=ser_add(Bc,sc(cc*f%M,term))
    x1m=[1,M-1]+[0]*(D-1)
    P=ser_add(ser_mul(Fp,x1m),Bi,Bc)
    Qh=ser_add(Bk,sc(-1,ser_mul([1,M-3]+[0]*(D-1),Fp)))
    T=[0]*(D+1)                    # t^p mod p = x^p/(1-2x^p)
    for m in range(1,D//p+1): T[m*p]=pow(2,m-1,M)
    onepT=ser_add([1]+[0]*D,T); onemT=ser_add([1]+[0]*D,sc(-1,T))
    alpha=ser_mul(ser_mul(P,T),ser_inv(onepT))
    beta=sc(-1,ser_add(ser_mul(ser_mul(P,onemT),ser_inv(onepT)),Qh))
    # A' = x t^{p-1} U_p / p ; target x t^{p-1} (1-4x^2)^{(p-1)/2}
    tgt=ser_mul(ser_mul(X1,tp[p-1]),[comb((p-1)//2,m//2)*(-4)**(m//2)%M if m%2==0 and m//2<=(p-1)//2 else 0 for m in range(D+1)])
    print(p,"beta==0:",all(v==0 for v in beta)," alpha==target:",all((a-b)%M==0 for a,b in zip(alpha,tgt)))
    if not all(v==0 for v in beta): print("  beta first nonzero:",[(i,v) for i,v in enumerate(beta) if v][:5])
    if not all((a-b)%M==0 for a,b in zip(alpha,tgt)): print("  alpha-target:",[(i,(a-b)%M) for i,(a,b) in enumerate(zip(alpha,tgt)) if (a-b)%M][:5])
for p in map(int,sys.argv[1:]): run(p,3*p)
