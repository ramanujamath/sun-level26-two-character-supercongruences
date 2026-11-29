import subprocess,ast
from fractions import Fraction as Fr
data={}
for p in (17,19,23,31,47):
    out=subprocess.run(['python3','Pfit.py',str(p)],capture_output=True,text=True).stdout.strip().split('\n')[-1]
    d=ast.literal_eval(out)
    data[p]=([d.get(('thF0',m),0) for m in range(6)],[d.get(('thH0',m),0) for m in range(6)])
def crt(rs):
    N=1;x=0
    for p,r in rs:
        x=x+N*((r-x)*pow(N,-1,p)%p); N*=p
    return x%N,N
def ratrec(a,N):
    r0,r1=N,a; s0,s1=0,1
    import math
    while r1*r1*2>N: q=r0//r1; r0,r1=r1,r0-q*r1; s0,s1=s1,s0-q*s1
    return Fr(r1,s1) if s1 else None
for nm,i in (("RF",0),("RH",1)):
    print(nm)
    for p in data: print(" ",p,data[p][i])
    # normalize by coefficient 0
    for m in range(6):
        a,N=crt([(p,data[p][i][m]*pow(data[p][i][0],-1,p)%p) for p in data])
        print("  ratio c%d/c0"%m, ratrec(a,N))
print("alpha/beta per prime:")
rs=[]
for p in data:
    RF,RH=data[p]; k=next(m for m in range(6) if RH[m]%p)
    r=RF[k]*pow(RH[k],-1,p)%p; rs.append((p,r)); print(p,r)
a,N=crt(rs); print("recon",ratrec(a,N))
