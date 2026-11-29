from fractions import Fraction as Fr
from math import comb
N=14
H=[Fr(0)]
for k in range(1,3*N): H.append(H[-1]+Fr(1,k))
# series in t: x = t/(1+2t), z=t.  x^s = t^s (1+2t)^{-s}
def inv_pow(s,N):  # (1+2t)^{-s} coefficients
    return [Fr(comb(s+k-1,k)*(-2)**k) if s>0 else (Fr(1) if k==0 else Fr(0)) for k in range(N)]
F=[Fr(0)]*N; A=[Fr(0)]*N; G=[Fr(0)]*N
for n in range(N):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j
            if n+s>=N: continue
            c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            al=4*H[n]-2*H[n-i]-2*H[n-j]; ga=2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j]
            ip=inv_pow(s,N)
            for k in range(N-n-s):
                F[n+s+k]+=c*ip[k]; A[n+s+k]+=c*al*ip[k]; G[n+s+k]+=c*ga*ip[k]
# log(1+2t)
L=[Fr(0)]+[Fr((-1)**(k+1)*2**k,k) for k in range(1,N)]
FL=[sum(F[a]*L[k-a] for a in range(k+1)) for k in range(N)]
D=[FL[k]+A[k]-G[k]/2 for k in range(N)]
print("y1-y2 on curve:",D[:8])
