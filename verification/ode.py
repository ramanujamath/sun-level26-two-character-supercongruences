from math import comb
P=(1<<61)-1
def Sn(n,x):
    return sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*pow(x,i+j,P) for i in range(n+1) for j in range(n+1))%P
def rank(M):
    M=[r[:] for r in M]; rk=0; cols=len(M[0])
    for c in range(cols):
        piv=next((i for i in range(rk,len(M)) if M[i][c]),None)
        if piv is None: continue
        M[rk],M[piv]=M[piv],M[rk]; iv=pow(M[rk][c],-1,P)
        M[rk]=[v*iv%P for v in M[rk]]
        for i in range(len(M)):
            if i!=rk and M[i][c]:
                f=M[i][c]; M[i]=[(a-f*b)%P for a,b in zip(M[i],M[rk])]
        rk+=1
    return rk
import sys
x0=pow(11,-1,P) if sys.argv[1]=='1' else pow(18,-1,P)
N=150
a=[Sn(n,x0) for n in range(N)]
best=None
for d in range(1,10):
  for r in range(1,14):
    unk=(r+1)*(d+1)
    if unk+12>N-r: continue
    rows=[[pow(n,e,P)*a[n-k]%P for k in range(r+1) for e in range(d+1)] for n in range(r,r+unk+12)]
    if rank(rows)<unk: print("order",r,"deg",d); best=1; break
  if best: break
