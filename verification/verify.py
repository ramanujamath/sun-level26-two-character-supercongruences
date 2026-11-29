from trunc import S, primes, jac
from math import isqrt
def tsum(A,B,x,m,p,k=2):
    M=p**k; xi=pow(x,-1,M); mi=pow(m,-1,M)
    return sum((A*n+B)*S(n,xi,M)*pow(mi,n,M) for n in range(p))%M
def rep(p,a,b):  # p=a x^2+b y^2
    for y in range(isqrt(p//b)+1):
        r=p-b*y*y
        if r%a==0 and isqrt(r//a)**2==r//a: return isqrt(r//a)
