# test Dwork-type relation for the log identity: E = Qh_inf - Qh_trunc * F^sigma  (mod p), is E/F_p a series in x^p?
import sys
from math import comb
exec(open('alphabeta.py').read().split("for p in map(int")[0].replace("def run(p,D):","def setup(p,D):").replace("    print(p,\"beta==0:\"","    return locals()\n    print(p,\"beta==0:\""))
def test(p,D):
    L=setup(p,D); M=p
    ser_mul=L['ser_mul']; ser_add=L['ser_add']; sc=L['sc']; ser_inv=L['ser_inv']
    Fp=L['Fp']; Qh=L['Qh']; P=L['P']
    t=L['t']
    # Qh_inf = -(1+4t)^(-1/2) mod p as series in x: (1+4t)^(-1/2)= sum C(2m,m)(-t)^m
    tp=[ [1]+[0]*D ]
    for m in range(1,D+1): tp.append(ser_mul(tp[-1],t))
    s=[0]*(D+1)
    for m in range(D+1): s=ser_add(s,sc(comb(2*m,m)*(-1)**m,tp[m]))
    Qinf=sc(-1,s); Pinf=s
    # F^sigma = F(x^p,t^p) mod p : F(x,t) series in x: need F full series mod p up to degree D
    # F(x,t)=sum_k S_k(x) t^k ; compute F as series in x up to degree D//p then substitute x->x^p
    d=D//p
    Ff=[0]*(d+1)
    for k in range(d+1):
        for i in range(k+1):
            for j in range(k+1):
                ss=i+j
                c=comb(k,i)**2*comb(k,j)**2*comb(ss,i)
                term=[0]*(d+1)
                if ss<=d: term[ss]=1
                tk=[1]+[0]*d
                # t^k in x up to degree d
                tt=[0,1]+[0]*(d-1) if d>=1 else [0]
                tt=[0]*(d+1)
                for m in range(d): tt[m+1]=pow(2,m,M)
                pw=[1]+[0]*d
                for _ in range(k):
                    nw=[0]*(d+1)
                    for a,va in enumerate(pw):
                        if va:
                            for b,vb in enumerate(tt[:d+1-a]): nw[a+b]=(nw[a+b]+va*vb)%M
                    pw=nw
                prod=[0]*(d+1)
                for a,va in enumerate(term):
                    if va:
                        for b,vb in enumerate(pw[:d+1-a]): prod[a+b]=(prod[a+b]+va*vb)%M
                Ff=[(u+c*v)%M for u,v in zip(Ff,prod)]
    Fs=[0]*(D+1)
    for m in range(d+1): Fs[m*p]=Ff[m]
    for nm,inf,tr in (("Qh",Qinf,Qh),("P",Pinf,P)):
        E=ser_add(inf,sc(-1,ser_mul(tr,Fs)))
        R=ser_mul(E,ser_inv(Fp))
        nonp=[m for m,v in enumerate(R) if v and m%p]
        print(p,nm,": E/F_p only in powers of x^p?",not nonp, nonp[:6])
        if not nonp: print("    E/F_p (coeffs at x^{mp}):",[R[m*p] for m in range(d+1)])
for p in map(int,sys.argv[2:]): test(p,int(sys.argv[1])*p)
def test2(p,D):
    L=setup(p,D); M=p
    ser_mul=L['ser_mul']; ser_add=L['ser_add']; sc=L['sc']; ser_inv=L['ser_inv']; t=L['t']; tgt=L['tgt']; Fp=L['Fp']
    import itertools
    tp=[[1]+[0]*D]
    for m in range(1,D+1): tp.append(ser_mul(tp[-1],t))
    s=[0]*(D+1)
    for m in range(D+1): s=ser_add(s,sc(comb(2*m,m)*(-1)**m,tp[m]))
    # recompute F^sigma via test's code path: reuse by calling test internals is messy; recompute quickly
    d=D//p; Ff=[0]*(d+1)
    tt=[0]*(d+1)
    for m in range(d): tt[m+1]=pow(2,m,M)
    for k in range(d+1):
        pw=[1]+[0]*d
        for _ in range(k):
            nw=[0]*(d+1)
            for a,va in enumerate(pw):
                if va:
                    for b,vb in enumerate(tt[:d+1-a]): nw[a+b]=(nw[a+b]+va*vb)%M
            pw=nw
        for i in range(k+1):
            for j in range(k+1):
                ss=i+j
                if ss>d: continue
                c=comb(k,i)**2*comb(k,j)**2*comb(ss,i)%M
                for b,vb in enumerate(pw[:d+1-ss]): Ff[ss+b]=(Ff[ss+b]+c*vb)%M
    Fs=[0]*(D+1)
    for m in range(d+1): Fs[m*p]=Ff[m]
    for nm,inf,tr in (("Qh",sc(-1,s),L['Qh']),("P",s,L['P'])):
        E=ser_add(inf,sc(-1,ser_mul(tr,Fs)))
        # divide by A' = tgt (starts at x^p): shift
        v=next(m for m,c in enumerate(tgt) if c)
        num=E[v:]+[0]*v; den=tgt[v:]+[0]*v
        R=ser_mul(num,ser_inv(den))[:D+1-v]
        nonp=[m for m,c in enumerate(R) if c and m%p]
        print(p,nm,"E/A' sigma-series (to deg",D-v,")?",not nonp,nonp[:5]," coeffs:",[R[m*p] for m in range((D-v)//p+1)])
for p in (5,7): test2(p,6*p)
