from trunc import primes, jac
def sqrt_mod(a,p):
    a%=p
    for r in range(p):
        if r*r%p==a: return r
def fibre_count(p,x,z,w):
    # points on P1xP1 of z(U1+U0)(U0+aU1)(V1+V0)(V0+bV1) - U0U1V0V1, a=x(1+w), b=x(1+1/w)
    a=x*(1+w)%p; b=x*(1+pow(w,-1,p))%p
    P1=[(t,1) for t in range(p)]+[(1,0)]
    c=0
    for U0,U1 in P1:
        for V0,V1 in P1:
            if (z*(U1+U0)*(U0+a*U1)*(V1+V0)*(V0+b*V1)-U0*U1*V0*V1)%p==0: c+=1
    return c
for name,(xn,xd,zn,zd,disc,s,bad) in {'1':(1,11,1,9,14157,119,{2,3,11,13}),'2':(1,18,1,16,None,None,{2,3,5,13})}.items():
    if name=='2':
        # find w+1/w for CM2: 321.99689438+0.00310562 = 322
        s=322; disc=s*s-4
    print("series",name,"w+1/w=",s,"disc",disc)
    for p in primes(110):
        if p in bad or p<5 or jac(disc%p,p)!=1: continue
        r=sqrt_mod(disc,p); i2=pow(2,-1,p)
        x=xn*pow(xd,-1,p)%p; z=zn*pow(zd,-1,p)%p
        for w in ((s+r)*i2%p,(s-r)*i2%p):
            c=fibre_count(p,x,z,w)
            print(f"  p={p} w={w} #fibre={c} (2p={2*p}: split / 2: swapped)  chars:",
                  {D:jac(D%p,p) for D in ((-3,-39,13) if name=='1' else (-10,-2,5))})
