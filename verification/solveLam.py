import pickle, itertools, sys
from fractions import Fraction as Fr
p,v,LZ,C,F=pickle.load(open('contrib_7.pkl','rb'))
DZ=LZ-p*v-1
def vp(x):
    if x==0: return 99
    n,d=x.numerator,x.denominator; k=0
    while n%p==0: n//=p;k+=1
    while d%p==0: d//=p;k-=1
    return k
def ser(k,l,j): return C[k][l][j]
def comb_(terms,j):
    s=[Fr(0)]*LZ
    for (k,l),c in terms.items():
        s=[a+c*b for a,b in zip(s,ser(k,l,j))]
    return s
fixed={(0,0):Fr(1),(1,1):Fr(p),(2,2):Fr(p*p)}
free={'beta':{(0,1):Fr(1,p),(1,2):Fr(1)},'gamma':{(0,2):Fr(1)},'delta':{(0,3):Fr(1)},'eps':{(3,2):Fr(1)},'mu':{(3,3):Fr(1)}}
Fp=[F[n] if n<p else 0 for n in range(LZ)]
base=comb_(fixed,0)
A={nm:comb_(t,0) for nm,t in free.items()}
print("valuations of Phi00 contributions (coeff Z^-1 .. Z^12):")
for nm,s in [('base',base)]+list(A.items()):
    print(f"{nm:6s}",[vp(s[k]) for k in range(0,p*v+13)])
print("F_p    ",[99]*p*v+[vp(Fp[n]) for n in range(13)])
off=p*v
print("n, base_n - F_n, A_delta_n, A_mu_n, ratio (F-base)/A_mu:")
for n in range(0,10):
    b=base[off+n]; f=Fp[n] if n<p else Fr(0)
    am=A['mu'][off+n]; ad=A['delta'][off+n]
    print(n, b-f, ad, am, (f-b)/am if am else None)
