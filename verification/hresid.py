# predict the mod-p residual of the H column from the mod-p^2 Lucas lemma
import pickle,sys
from fractions import Fraction as Fr
from math import comb
G,h,F,lam=pickle.load(open('frobdata_410.pkl','rb'))
def modp(x,p): x=Fr(x); assert x.denominator%p, "not p-integral"; return x.numerator*pow(x.denominator,-1,p)%p
def run(p):
    iv=lambda a: pow(a%p,-1,p)
    Hm=[0]*(2*p+2)
    for k in range(1,2*p+2): Hm[k]=(Hm[k-1]+(iv(k) if k%p else 0))%p
    def Cb(n,k): return comb(n,k) if 0<=k<=n else 0
    q=((pow(11,p-1,p*p)-1)//p)%p
    def dl(N,K):
        a,b=divmod(N,p); c,d=divmod(K,p)
        return (a*Hm[b]-c*Hm[d]-(a-c)*Hm[b-d])%p
    def L1(n1,i1,j1,s): return (2*Hm[s]-3*Hm[i1]-3*Hm[j1]+2*Hm[n1-i1]+2*Hm[n1-j1])%p
    actual=[];pred=[]
    for n in range(p*p):
        n1,n0=divmod(n,p)
        r=Fr(h[n])-(Fr(h[n0])*F[n1]+F[n0]*Fr(h[n1])/p)
        actual.append(modp(r,p))
        s=0
        for i in range(n+1):
            i1,i0=divmod(i,p)
            if i0>n0: continue
            for j in range(n+1):
                j1,j0=divmod(j,p)
                if j0>n0: continue
                w=pow(11,(2*n0-i0-j0)+(2*n1-i1-j1),p)  # 11^... mod p (exponent>=0 here)
                bot=(comb(n0,i0)*comb(n0,j0))**2; top=(comb(n1,i1)*comb(n1,j1))**2
                if i0+j0<p:
                    c0=bot*comb(i0+j0,i0); c1=top*comb(i1+j1,i1)
                    d=(2*dl(n,i)+2*dl(n,j)+dl(i+j,i)+q*(2*n1-i1-j1))%p
                    s+=w*c0*c1*L1(n1,i1,j1,i1+j1)*d
                else:
                    b_=i0+j0-p; d_=i0
                    f=(-1)**(d_-b_-1)*iv(d_*comb(d_-1,b_))
                    s+=w*bot*top*f*comb(i1+j1,i1)*((i1+j1+1)*L1(n1,i1,j1,i1+j1+1)-L1(n1,i1,j1,i1+j1)-2)
        pred.append(s*iv(500)%p)
    bad=[n for n in range(p*p) if actual[n]!=pred[n]]
    print(f"p={p}: residual nonzero at {sum(1 for a in actual if a)} of {p*p} coeffs; prediction mismatches: {len(bad)}",bad[:10])
for p in map(int,sys.argv[1:]): run(p)
