# structure of the bad class: elementary divisors of HW(2), and whether ker(k) is a Frobenius-stable subcrystal
import hw2, sys
from fractions import Fraction as Fr
def HWmat(p,x,z,N):
    M=p**N
    g=hw2.g_poly(x); gm={k:hw2.red(v,M) for k,v in g.items()}
    pts=sorted(set(g)|{(0,0,0)})
    zm=hw2.red(z,M); zs=pow(zm,p,M)
    f={k:(-zm*v)%M for k,v in gm.items()}; f[(0,0,0)]=(f.get((0,0,0),0)+1)%M
    fs={(p*k[0],p*k[1],p*k[2]):(-zs*v)%M for k,v in gm.items()}; fs[(0,0,0)]=(fs.get((0,0,0),0)+1)%M
    fp2=hw2.powr(f,p-2,M); fp=hw2.pmul(fp2,f,M); fpp=hw2.pmul(fp,f,M)
    F2s=hw2.pmul(fp2,{k:2*v%M for k,v in fs.items()},M)
    def co(m):
        s=F2s.get(m,0)
        for a,c in fp2.items():
            y=fpp.get((m[0]-a[0],m[1]-a[1],m[2]-a[2]))
            if y: s-=c*y
        return s%M
    HW=[[co((p*v[0]-u[0],p*v[1]-u[1],p*v[2]-u[2])) for v in pts] for u in pts]
    return pts,HW,g,M
def val(y,p):
    if y==0: return 99
    v=0
    while y%p==0: y//=p; v+=1
    return v
def elem_div(A,p,M):
    A=[r[:] for r in A]; n=len(A); out=[]
    for c in range(n):
        best=None
        for i in range(c,n):
            for j in range(c,n):
                v=val(A[i][j]%M,p)
                if best is None or v<best[0]: best=(v,i,j)
        v,i,j=best; out.append(v)
        A[c],A[i]=A[i],A[c]
        for r in A: r[c],r[j]=r[j],r[c]
        if v>=99: continue
        u=pow(A[c][c]//p**v,-1,M)
        for i2 in range(c+1,n):
            fac=(A[i2][c]//p**v)*u%M
            A[i2]=[(a-fac*b)%M for a,b in zip(A[i2],A[c])]
        for j2 in range(c+1,n):
            fac=(A[c][j2]//p**v)*u%M
            for r in A: r[j2]=(r[j2]-fac*r[c])%M
    return sorted(out)
if __name__=="__main__":
    p=int(sys.argv[1]) if __name__=="__main__" else 0
    for z in ():
        pts,HW,g,M=HWmat(p,Fr(1,11),z,6)
        ed=elem_div(HW,p,M)
        from collections import Counter
        k=[0]*len(pts)
        for q,c in (((-1,-1,-1),1),((-1,-1,0),-1),((-1,-1,1),1)): k[pts.index(q)]=c
        Hk=[sum(HW[u][v]*k[v] for v in range(len(pts)))%M for u in range(len(pts))]
        vals=[val(y,p) for y in Hk]
        # is HW k proportional to k mod p^3 ?
        kg=sum(k[pts.index(q)]*g[q] for q in g)
        print(f"z={z}: elementary-divisor valuations {dict(Counter(ed))}; min v_p of HW.k = {min(vals)}; k.g = {kg}")
    print("restricted to K = ker(k):")
    for z in (Fr(2,7),Fr(1,9),Fr(1,16)):
        pts,HW,g,M=HWmat(p,Fr(1,11),z,6)
        a,b,c=[pts.index(q) for q in ((-1,-1,-1),(-1,-1,0),(-1,-1,1))]
        basis=[]
        for v in range(len(pts)):
            if v in (a,b,c): continue
            e=[0]*len(pts); e[v]=1; basis.append(e)
        for v in (a,c):
            e=[0]*len(pts); e[v]=1; e[b]=1; basis.append(e)
        rows=[[sum(e[u]*HW[u][v] for u in range(len(pts)))%M for v in range(len(pts))] for e in basis]
        # image lies in K (k.row = 0 mod p^2); coordinates in basis: drop column b, columns a,c give coeff of the paired vectors
        cols=[v for v in range(len(pts)) if v!=b]
        R=[[r[v] for v in cols] for r in rows]
        from collections import Counter
        print(f" z={z}: K-block elementary divisors {dict(Counter(elem_div(R,p,p**2*0+M)))}")
