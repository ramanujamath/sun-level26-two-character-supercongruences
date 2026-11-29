from fractions import Fraction as Fr
from math import comb
from trunc import primes, jac
N=230
# integer coefficients of G(t)=sum_n S_n(t/(1+2t)) t^n up to t^N
# S_n(x)=sum_m s_{n,m} x^m ; term t^{n+m}(1+2t)^{-m}
G=[0]*(N+1)
inv=[[0]*(N+1) for _ in range(2*N+1)]  # (1+2t)^{-m} coeffs
for m in range(0,N+1):
    for k in range(0,N+1-m): inv[m][k]=comb(m+k-1,k)*(-2)**k if m>0 else (1 if k==0 else 0)
for n in range(N+1):
    s=[0]*(2*n+1)
    for i in range(n+1):
        ci=comb(n,i)**2
        for j in range(n+1): s[i+j]+=ci*comb(n,j)**2*comb(i+j,i)
    for m in range(len(s)):
        if n+m>N: break
        for k in range(N+1-n-m): G[n+m+k]+=s[m]*inv[m][k]
Z=[0]*(N+1)
for n in range(N+1): Z[n]=G[n]-(2*Z[n-1] if n else 0)
print(Z[:8])
import pickle; pickle.dump(Z,open('Z.pkl','wb'))
