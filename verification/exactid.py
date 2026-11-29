# exact identities on the curve (as power series in t, to order N):
#  B_k^full - (1-3x) F = -(1-2x)/sqrt(1-4x^2),   B_i^full + (1-x) F = (1-2x)/sqrt(1-4x^2),   x=t/(1+2t)
exec(open('Ly1.py').read().split('print("L F:"')[0].replace("N=14","N=16"))
from fractions import Fraction as Fr
def bsum(weight):
    # sum c*w*b*x^s t^k with b = x + (1-x)s - (1-3x)k as series in t
    R=[Fr(0)]*(N+1)
    for k in range(N+1):
        for i in range(k+1):
            for j in range(k+1):
                s=i+j; c=comb(k,i)**2*comb(k,j)**2*comb(s,i)*weight(k,i,j)
                if c==0: continue
                tk=[Fr(0)]*(N+1); tk[k]=Fr(1)
                m=ser_mul(xp[s],tk)
                bb=[a*(1-s+3*k) for a in xs]; bb[0]+=s-k      # x(1-s+3k) + (s-k)
                R=[r+c*v for r,v in zip(R,ser_mul(m,bb))]
    return R
F=build(lambda k,i,j:1)[0]
Bk=bsum(lambda k,i,j:4*H(k)-2*H(k-i)-2*H(k-j))
Bi=bsum(lambda k,i,j:2*H(k-i)-3*H(i)+H(i+j))
onem3x=[Fr(1)]+[Fr(0)]*N; onem3x=[a-3*b for a,b in zip(onem3x,xs)]
onemx=[a-b for a,b in zip([Fr(1)]+[Fr(0)]*N,xs)]
lhs1=[a-b for a,b in zip(Bk,ser_mul(onem3x,F))]
lhs2=[a+b for a,b in zip(Bi,ser_mul(onemx,F))]
# rhs: (1-2x)(1-4x^2)^(-1/2) in t: 1/sqrt(1+4t) = sum C(2m,m)(-t)^m
r=[Fr(comb(2*m,m)*(-1)**m) for m in range(N+1)]
print("identity 1:", all(a==-b for a,b in zip(lhs1,r)))
print("identity 2:", all(a==b for a,b in zip(lhs2,r)))
