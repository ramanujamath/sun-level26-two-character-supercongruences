import numpy as np
def count(p,x,z):
    a=np.arange(1,p,dtype=np.int64)
    inv=np.array([pow(int(t),-1,p) for t in a],dtype=np.int64)
    # B(v,w)= (1+v)*(1+x(1+1/w)/v)  shape (p-1,p-1)
    Bvw=((1+a)[:,None]*((1+x*((1+inv)[None,:])%p*inv[:,None])%p))%p
    tot=0
    for ui in range(p-1):
        u=ui+1; iu=int(inv[ui])
        A=((1+u)*((1+x*(1+a)%p*iu)%p))%p   # depends on w
        L=(Bvw*A[None,:])%p
        tot+=int(np.count_nonzero((z*L)%p==1))
    return tot
