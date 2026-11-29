import numpy as np, sys
from trunc import primes, jac
from count import cmtrace
def fibre_data(p,x,z,w):
    # P1xP1 count and singularity flag for F= z(U1+U0)(U0+aU1)(V1+V0)(V0+bV1)-U0U1V0V1, w finite nonzero
    a=x*(1+w)%p; b=x*(1+pow(w,-1,p))%p
    pts=[(t,1) for t in range(p)]+[(1,0)]
    U=np.array(pts,dtype=np.int64); 
    U0,U1=U[:,0][:,None],U[:,1][:,None]; V0,V1=U[:,0][None,:],U[:,1][None,:]
    PU=(U1+U0)*(U0+a*U1)%p; QV=(V1+V0)*(V0+b*V1)%p
    F=(z*PU*QV-U0*U1*V0*V1)%p
    on=(F==0)
    # partial derivatives
    dPU0=((U0+a*U1)+(U1+U0))%p; dPU1=(a*(U1+U0)+(U0+a*U1))%p
    dQV0=((V0+b*V1)+(V1+V0))%p; dQV1=(b*(V1+V0)+(V0+b*V1))%p
    FU0=(z*dPU0*QV-U1*V0*V1)%p; FU1=(z*dPU1*QV-U0*V0*V1)%p
    FV0=(z*PU*dQV0-U0*U1*V1)%p; FV1=(z*PU*dQV1-U0*U1*V0)%p
    sing=on&(FU0==0)&(FU1==0)&(FV0==0)&(FV1==0)
    return int(on.sum()), int(sing.sum())
which=sys.argv[1]
if which=='1': xn,xd,zn,zd,forms,bad,ch=1,11,1,9,((1,78),(2,39),(3,26),(6,13)),{2,3,5,11,13},(13,-39,-3)
else: xn,xd,zn,zd,forms,bad,ch=1,18,1,16,((1,130),(2,65),(5,26),(10,13)),{2,3,5,13,17},(5,-2,-10)
rows=[]
for p in primes(int(sys.argv[2])):
    if p in bad: continue
    x=xn*pow(xd,-1,p)%p; z=zn*pow(zd,-1,p)%p
    smooth=0; sing_fibres=[]
    for w in range(1,p):
        c,s=fibre_data(p,x,z,w)
        if s==0: smooth+=p+1-c
        else: sing_fibres.append((w,c,s))
    t=cmtrace(p,forms)
    rows.append((p,smooth,t,[jac(D%p,p) for D in ch]))
    print(p,"sum_smooth a_w=",smooth," a_T=",t," (sum+a_T)/p=",(smooth+t)/p," chars",dict(zip(ch,[jac(D%p,p) for D in ch])),
          " sing fibres (#pts,#nodes):",sorted(set((c,s) for w,c,s in sing_fibres)),flush=True)
