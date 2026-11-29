import pickle,sys
from fractions import Fraction as Fr
sys.argv=['x','5']
src=open('lucasdef2.py').read().split("Hh=[Fr(0)]")[0]
exec(src)
xn,xd,coef=pickle.load(open('pf_1_11.pkl','rb'))
O=4; Dg=8
def PP(i,s): return sum(coef[(i,e)]*s**e for e in range(O+1))
x0=Fr(1,11); N=40
# deformed coefficients: Fd[(a,b)][n] for Z-series (Z^n coefficient = sum ... *121^n) ; include x0^{i+j}
Fd={m:[Fr(0)]*N for m in [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]}
for n in range(N):
    for i in range(n+3):
        for j in range(n+3):
            v=cdef(n,i,j,1)
            w=x0**(i+j)*121**n
            for k,c in v.items(): Fd[k][n]+=c*w
# Y = Z^e * sum Fd Z^n (log Z part), x0^{2d} factor: treat log x0 as symbol L; 
# apply operator L = sum_i Z^i P_i(theta); on Z^{n+e}: theta -> (n+e). residual R(e,d) coefficient Z^{n+e}:
# R_n = sum_i P_i(n-i+e) Fd_{n-i}(e,d)  as bivariate series to order 2
def Pser(i,m):  # P_i(m+e) as series in e (dict)
    out={}
    for e_ in range(O+1):
        c=coef[(i,e_)]
        for k in range(0,min(e_,2)+1):
            from math import comb as cb
            out[(k,0)]=out.get((k,0),0)+c*cb(e_,k)*Fr(m)**(e_-k)
    return out
res=[]
for n in range(N):
    tot={}
    for i in range(0,min(Dg,n)+1):
        f={k:Fd[k][n-i] for k in Fd}
        for k,v in mul(Pser(i,n-i),f).items(): tot[k]=tot.get(k,0)+v
    res.append(tot)
for k in [(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)]:
    print(k,[res[n].get(k,0) for n in range(1,6)])
a=Fr(1); b=Fr(875,3)/500*a
c=-(a*res[2][(2,0)]+b*res[2][(1,1)])/res[2][(0,2)]
print("a,b,c",a,b,c, "a-2b+c",a-2*b+c)
print([a*res[n].get((2,0),0)+b*res[n].get((1,1),0)+c*res[n].get((0,2),0) for n in range(1,N)][:12])
