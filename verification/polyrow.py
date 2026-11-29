# Proposition prop:L01red, conditions (i) and (ii), on the level-26 curve.
# (i)  phi_0 (trial a = 0) is a polynomial mod p^2: prints the degree of each entry.
# (ii) for a = k p, k = 1..kmax, phi_{kp} - phi_0 mod p^2 is not rational: prints the Berlekamp-Massey
#      linear complexity (over F_p) of its second p-adic digit on the full prefix (generic value ~ half).
# Usage: python3 polyrow.py p N [kmax]      (needs lam01b.py in the same directory)
import sys,runpy,io,contextlib,os
p0,N0=sys.argv[1],sys.argv[2]; kmax=int(sys.argv[3]) if len(sys.argv)>3 else 2
sys.argv=['lam01b.py',p0,N0]
with contextlib.redirect_stdout(io.StringIO()):
    G=runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)),'lam01b.py'))
p=G['p'];N=G['N'];mul=G['mul'];P=G['P'];pS=G['pS'];Zi=G['Zi'];W1=G['W1'];W2=G['W2'];Cof=G['Cof'];idet=G['idet'];BM=G['BM']
Lp=N-p-5
def row(k):
    Aa=k*p; ZH=[(x*pS)%P for x in W1]
    v0=[(x*pS*pS)%P for x in Zi]
    v1=[(Aa*x*pS*pS+p*y)%P for x,y in zip(Zi,ZH)]
    v2=[(Aa*Aa*x*pS*pS+2*Aa*p*y+p*p*z)%P for x,y,z in zip(Zi,ZH,W2)]
    out=[]
    for j in range(3):
        s=[(a+b+c)%P for a,b,c in zip(mul(v0,Cof[j][0]),mul(v1,Cof[j][1]),mul(v2,Cof[j][2]))]
        ph=mul(s,idet)[:Lp]; assert all(x%pS**6==0 for x in ph)
        out.append([(x//pS**6)%(p*p) for x in ph])
    return out
r0=row(0)
degs=[max([k for k,x in enumerate(e) if x] or [-1]) for e in r0]
print(f"p={p} prefix={Lp}  (i) degrees of phi_0 mod p^2: {degs}  (2p-2={2*p-2})")
lcs=[]
for k in range(1,kmax+1):
    rk=row(k)
    d=[(a-b)%(p*p) for a,b in zip(rk[1],r0[1])]
    assert all(x%p==0 for x in d)
    lcs.append(BM([x//p for x in d]))
print(f"p={p}  (ii) LC of (phi_kp - phi_0)_1 / p mod p for k=1..{kmax}: {lcs}  (prefix/2={Lp//2})")
