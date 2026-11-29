# Four-dimensional Frobenius first row with Lambda = diag(1,p,p,p^2), theta-frame (omega, th_z, th_x, th_z^2),
# lift (x,z)->(x^p,z^p).  Checks phi = (w0,p w1,p w2,p^2 w3)(W^sigma)^{-1} = (F_p, pA_p, pB_p, 0) mod p^2.
import sys
from fractions import Fraction as Fr
from math import comb
p=int(sys.argv[1]); D=int(sys.argv[2])
e=0
while p**(e+1)<=2*D+2: e+=1
S=e                          # scale for h (denominators p^e)
M=2+12*S+6; P=p**M; pS=p**S
K=(D+1)
def idx(i,j): return i*K+j   # i = x-degree, j = z-degree
def zero(): return [0]*(K*K)
def mul(a,b):
    r=[0]*(K*K)
    nz=[(k,v) for k,v in enumerate(a) if v]
    nzb=[(k,v) for k,v in enumerate(b) if v]
    for k1,v1 in nz:
        i1,j1=divmod(k1,K)
        for k2,v2 in nzb:
            i2,j2=divmod(k2,K)
            if i1+i2<=D and j1+j2<=D: r[(i1+i2)*K+j1+j2]+=v1*v2
    return [v%P for v in r]
def add(*xs): return [sum(t)%P for t in zip(*xs)]
def sc(c,a): return [(c*v)%P for v in a]
def thz(a): return [(divmod(k,K)[1]*v)%P for k,v in enumerate(a)]
def thx(a): return [(divmod(k,K)[0]*v)%P for k,v in enumerate(a)]
def sig(a):
    r=zero()
    for k,v in enumerate(a):
        if v:
            i,j=divmod(k,K)
            if i*p<=D and j*p<=D: r[idx(i*p,j*p)]=v
    return r
def inv(a):
    # a[0] unit; Newton-free: solve a*r=1 by recursion in total order (i,j) lexicographic by degree
    a0=pow(a[0],-1,P); r=zero(); r[0]=a0
    order=sorted(range(K*K),key=lambda k:(sum(divmod(k,K)),k))
    for k in order[1:]:
        i,j=divmod(k,K); s=0
        for ii in range(i+1):
            for jj in range(j+1):
                if ii==0 and jj==0: continue
                v=a[idx(ii,jj)]
                if v: s+=v*r[idx(i-ii,j-jj)]
        r[k]=(-a0*s)%P
    return r
def tomod(fr,scale):
    a,b=fr.numerator,fr.denominator; v=0
    while b%p==0: b//=p; v+=1
    assert v<=scale,(fr,v,scale)
    return (a*p**(scale-v)*pow(b,-1,P))%P
H=[Fr(0)]
for k in range(1,4*D+4): H.append(H[-1]+Fr(1,k))
F=zero(); A=zero(); G=zero()
for n in range(D+1):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j
            if s>D: continue
            c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            F[idx(s,n)]+=c
            A[idx(s,n)]=A[idx(s,n)]+Fr(c)*(4*H[n]-2*H[n-i]-2*H[n-j]) if isinstance(A[idx(s,n)],Fr) else Fr(A[idx(s,n)])+Fr(c)*(4*H[n]-2*H[n-i]-2*H[n-j])
            G[idx(s,n)]=(G[idx(s,n)] if isinstance(G[idx(s,n)],Fr) else Fr(G[idx(s,n)]))+Fr(c)*(2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])
F=[v%P for v in F]
A=[tomod(Fr(v),S) for v in A]          # p^S * A
G2=[tomod(Fr(v)/2,S) for v in G]       # p^S * G/2
iF=inv(F)
hz=mul(A,iF); hx=mul(G2,iF)            # p^S h
# log-free parts at common scale p^{2S}
w0=sc(pS*pS,F); w1=sc(pS,A); w2=sc(pS,G2)
q=add(sc(3,mul(hz,hz)),sc(7,mul(hz,hx)),sc(3,mul(hx,hx)))
w3=mul(sc(pow(2,-1,P),F),q)            # 1/2 F q(h) at scale p^{2S}
r0=[w0,w1,w2,w3]
def Nz(v): return [zero(),v[0],zero(),add(sc(3,v[1]),sc(Fr(7,2).numerator*pow(2,-1,P),v[2]))]
def Nx(v): return [zero(),zero(),v[0],add(sc(7*pow(2,-1,P),v[1]),sc(3,v[2]))]
rz=[add(thz(a),b) for a,b in zip(r0,Nz(r0))]
rx=[add(thx(a),b) for a,b in zip(r0,Nx(r0))]
rzz=[add(thz(a),b) for a,b in zip(rz,Nz(rz))]
W=[[sig(x) for x in r] for r in (r0,rz,rx,rzz)]
# adjugate of 4x4
def det3(m):
    return add(mul(m[0][0],add(mul(m[1][1],m[2][2]),sc(-1,mul(m[1][2],m[2][1])))),
               sc(-1,mul(m[0][1],add(mul(m[1][0],m[2][2]),sc(-1,mul(m[1][2],m[2][0]))))),
               mul(m[0][2],add(mul(m[1][0],m[2][1]),sc(-1,mul(m[1][1],m[2][0])))))
def cof(i,j):
    rr=[k for k in range(4) if k!=i]; cc=[k for k in range(4) if k!=j]
    d=det3([[W[a][b] for b in cc] for a in rr])
    return d if (i+j)%2==0 else sc(-1,d)
C=[[cof(i,j) for j in range(4)] for i in range(4)]
det=add(*[mul(W[0][j],C[0][j]) for j in range(4)])
s6=pS**8   # W entries at scale p^{2S}; det = sum of 4-fold products -> p^{8S}
assert all(v%s6==0 for v in det); det=[(v//s6)%P for v in det]; idet=inv(det)
v=[sc(pS*pS,F),sc(p*pS,A),sc(p*pS,G2),sc(p*p,w3)]   # (y0, p y1, p y2, p^2 y3) log-free, scale p^{2S}
phi=[]
for j in range(4):
    # (v W^{-1})_j = sum_i v_i (W^{-1})_{ij} = sum_i v_i C[j][i]/det
    s=add(*[mul(v[i],C[j][i]) for i in range(4)])
    s=mul(s,idet)
    sc8=pS**8
    bad=sum(1 for x in s if x%sc8)
    phi.append([(x//sc8)%(p*p) for x in s]); 
    if bad: print("nonintegral entries in phi_%d:"%j,bad)
# l_p
Fp=zero(); Ap=zero(); Bp=zero()
for n in range(p):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j
            if s>D: continue
            c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            Fp[idx(s,n)]+=c
            Ap[idx(s,n)]=(Ap[idx(s,n)]+tomod(Fr(c)*(4*H[n]-2*H[n-i]-2*H[n-j]),0))%P
            Bp[idx(s,n)]=(Bp[idx(s,n)]+tomod(Fr(c)*(2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])/2,0))%P
lp=[[x%(p*p) for x in Fp],[(p*x)%(p*p) for x in Ap],[(p*x)%(p*p) for x in Bp],[0]*(K*K)]
for j in range(4):
    d=[k for k in range(K*K) if (phi[j][k]-lp[j][k])%(p*p)]
    print(p,"phi_%d - l_p,%d mod p^2: mismatches"%(j,j),len(d),"of",K*K, [divmod(k,K) for k in d[:5]])
print("nonzero coeffs F,A,W00,det:",sum(1 for x in F if x),sum(1 for x in A if x),sum(1 for x in W[0][0] if x),sum(1 for x in det if x))
print("phi0 sample",[phi[0][idx(i,j)] for i in range(3) for j in range(3)])
# negative control: Lambda_01 = p
v2=[v[0],add(v[1],sc(p,v[0])),v[2],v[3]]
s=add(*[mul(v2[i],C[1][i]) for i in range(4)]); s=mul(s,idet)
print("control: phi_1 with Lambda01=p differs at",sum(1 for k,x in enumerate(s) if ((x//pS**8)-lp[1][k])%(p*p)))
