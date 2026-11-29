from detA import *
def yun_factors(f):
    f=trim(f); out={}
    g=pgcd(f,deriv(f)); w=pdivmod(f,g)[0]; i=1
    while len(w)>1:
        y=pgcd(w,g); z=pdivmod(w,y)[0]
        if len(z)>1: out[i]=z
        w=y; g=pdivmod(g,y)[0]; i+=1
    return out
ev=lambda f,z: sum(c*pow(z,k,P) for k,c in enumerate(f))%P
for (xn,xd),(zn,zd) in (((1,11),(1,9)),((1,18),(1,16)),((1,5),(1,3))):
    x0=xn*pow(xd,-1,P)%P; z0=zn*pow(zd,-1,P)%P
    fac=yun_factors(det(getA(x0)))
    for m,f in fac.items():
        print(f"x={xn}/{xd}: factor mult {m} deg {len(f)-1}: value at z={zn}/{zd} ->", ev(f,z0)==0)
    # also: is z0 a root of the leading coefficient of A (apparent sing)?
