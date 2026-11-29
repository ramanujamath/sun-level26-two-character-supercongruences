# test for quadratic differential relation sum_{i<=j<=3} c_ij(z) th^i F th^j F = 0, F=sum S_n(x0) z^n
import sys
from math import comb
P=(1<<61)-1
def series(x0,N):
    a=[]
    for n in range(N):
        c=[comb(n,i)**2 for i in range(n+1)]
        s=[0]*(2*n+1)
        for i in range(n+1):
            for j in range(n+1): s[i+j]+=c[i]*c[j]*comb(i+j,i)
        a.append(sum(v*pow(x0,m,P) for m,v in enumerate(s))%P)
    return a
def mul(f,g,N):
    h=[0]*N
    for i,fi in enumerate(f[:N]):
        if fi:
            for j in range(N-i): h[i+j]=(h[i+j]+fi*g[j])%P
    return h
def nullity(cols,N):
    # columns = list of series (length N); return dim nullspace and a basis vector
    m=len(cols); M=[[cols[c][r] for c in range(m)] for r in range(N)]
    piv=[];r=0
    for c in range(m):
        p=next((i for i in range(r,N) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r]; iv=pow(M[r][c],-1,P); M[r]=[v*iv%P for v in M[r]]
        for i in range(N):
            if i!=r and M[i][c]:
                f=M[i][c]; M[i]=[(a-f*b)%P for a,b in zip(M[i],M[r])]
        piv.append(c); r+=1
    free=[c for c in range(m) if c not in piv]
    if not free: return 0,None
    fc=free[0]; v=[0]*m; v[fc]=1
    for row,c in enumerate(piv): v[c]=(-M[row][fc])%P
    return len(free),v
def test(x0,N,dmax):
    a=series(x0,N)
    th=[[pow(n,i,P)*a[n]%P for n in range(N)] for i in range(4)]
    prods={(i,j):mul(th[i],th[j],N) for i in range(4) for j in range(i,4)}
    for d in range(0,dmax+1):
        cols=[];lab=[]
        for (i,j),s in prods.items():
            for e in range(d+1):
                cols.append([0]*e+s[:N-e]); lab.append((i,j,e))
        k,v=nullity(cols,N)
        if k: return d,k,lab,v
    return None
if __name__=="__main__":
    x0=pow(int(sys.argv[1]),-1,P) if len(sys.argv)<3 else int(sys.argv[1])*pow(int(sys.argv[2]),-1,P)%P
    print(test(x0,int(sys.argv[-1]) if False else 200,16)[:2])
