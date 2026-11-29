import pickle, sys
from fractions import Fraction as Fr
pfile=sys.argv[1]
p,v,LZ,C,F=pickle.load(open(pfile,'rb'))
Q,b=pickle.load(open('regframe.pkl','rb'))
def vp(x):
    if x==0: return 99
    n,d=x.numerator,x.denominator; k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
b0p=[Fr(0)]*LZ
for k,c in enumerate(b[0]):
    if k*p<LZ: b0p[k*p]=c
def mul(x,y):
    r=[Fr(0)]*LZ
    for i,u in enumerate(x):
        if u:
            for j in range(LZ-i): r[i+j]+=u*y[j]
    return r
def entry(kl,frame):
    k,l=kl
    s=C[k][l][0]
    if frame=='reg': s=[x-y for x,y in zip(s,mul(b0p,C[k][l][3]))]
    return s
off=p*v
Fp=[F[n] if n<p else 0 for n in range(LZ)]
fixed={(0,0):1,(1,1):p,(2,2):p*p}
free=[(0,2),(0,3),(3,2),(3,3)]
for frame in ('jet','reg'):
    base=[Fr(0)]*LZ
    for kl,c in fixed.items(): base=[x+c*y for x,y in zip(base,entry(kl,frame))]
    A={kl:entry(kl,frame) for kl in free}
    print(f"[{frame}] Laurent part of base nonzero:",any(base[i]!=0 for i in range(off)))
    print(f"[{frame}] v_p(base - F_p):",[vp(base[off+n]-Fp[n]) for n in range(min(LZ-off,3*p))])
    for kl in free: print(f"[{frame}]  contrib {kl} v_p:",[vp(A[kl][off+n]) for n in range(min(LZ-off,3*p))][:2*p+3], " Laurent:",any(A[kl][i]!=0 for i in range(off)))
frame='reg'
base=[Fr(0)]*LZ
for kl,c in fixed.items(): base=[x+c*y for x,y in zip(base,entry(kl,frame))]
A02=entry((0,2),frame)
rat=[(n,(Fp[n]-base[off+n])/A02[off+n]) for n in range(p,min(LZ-off,3*p)) if A02[off+n]!=0]
print("ratios (F_p - base)/A02 for n>=p:")
for n,r in rat[:8]: print(" n=",n, r if len(str(r))<80 else str(r)[:80]+'...', " v_p=",vp(r))
def mod(x,M): return x.numerator*pow(x.denominator,-1,M)%M
print("ratios mod p  :",[mod(r,p) for n,r in rat[:20]])
print("ratios mod p^2:",[mod(r,p*p) for n,r in rat[:20]])
