import pickle
from fractions import Fraction as Fr
_,_,coef=pickle.load(open('../pf_1_18.pkl','rb'))
a=[[coef[(i,e)] for i in range(9)] for e in range(5)]   # a_e(Z) low->high, Z-variable
def trim(p):
    p=p[:]
    while len(p)>1 and p[-1]==0: p.pop()
    return p
def pmul(x,y):
    r=[Fr(0)]*(len(x)+len(y)-1)
    for i,u in enumerate(x):
        for j,v in enumerate(y): r[i+j]+=u*v
    return trim(r)
def psub(x,y):
    n=max(len(x),len(y)); return trim([(x[i] if i<len(x) else 0)-(y[i] if i<len(y) else 0) for i in range(n)])
def pdivmod(x,y):
    x=trim(x[:]); y=trim(y); q=[Fr(0)]*max(1,len(x)-len(y)+1)
    while len(x)>=len(y) and any(x):
        c=x[-1]/y[-1]; k=len(x)-len(y); q[k]=c
        for i,v in enumerate(y): x[i+k]-=c*v
        x=trim(x)
        if len(x)<len(y): break
    return trim(q),x
def pinvmod(x,m):
    # extended Euclid over Q
    r0,r1=trim(m),trim(pdivmod(x,m)[1]); s0,s1=[Fr(0)],[Fr(1)]
    while any(r1) and len(trim(r1))>0 and not (len(r1)==1 and r1[0]==0):
        q,r=pdivmod(r0,r1); r0,r1=r1,r; s0,s1=s1,psub(s0,pmul(q,s1))
    assert len(r0)==1, "not coprime"
    return [c/r0[0] for c in s0]
# true quartic Delta in Z (z = 121 Z)
D=[2125764,-10707552,15208641,-8595472,1183744]
DZ=[Fr(c*324**i) for i,c in enumerate(D)]
Q,rem=pdivmod(a[4],DZ); assert not any(rem), rem
print("apparent quartic Q(Z) degree",len(Q)-1)
# consistency check: Q | (a3 + Z Q' kappa Delta) not needed; compute b_i
inv3=pinvmod(a[3],Q)
Zinv=pinvmod([Fr(0),Fr(1)],Q)
b=[]
for i in range(3):
    beta=pdivmod(pmul(pmul(a[i],inv3),Zinv),Q)[1]
    b.append(trim([Fr(0)]+beta))     # b_i = Z*beta_i
for i in range(3): print(f"b{i} degree",len(b[i])-1, "coeff denominators primes:", sorted({d for c in b[i] for d in [c.denominator]})[:3])
pickle.dump((Q,b),open('regframe.pkl','wb'))
# check regularity: compute connection entries and verify divisibility
