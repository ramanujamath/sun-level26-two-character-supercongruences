from trunc import jac
UNIT={5:(1,1),2:(2,1),13:(3,1),3:(4,-1),29:(5,1)}
def lucasU(n,a,c,M):
    # U_0=0,U_1=1,U_{n+1}=a U_n + c U_{n-1} mod M via matrix power
    def mm(X,Y): return [[(X[0][0]*Y[0][0]+X[0][1]*Y[1][0])%M,(X[0][0]*Y[0][1]+X[0][1]*Y[1][1])%M],[(X[1][0]*Y[0][0]+X[1][1]*Y[1][0])%M,(X[1][0]*Y[0][1]+X[1][1]*Y[1][1])%M]]
    R=[[1,0],[0,1]]; B=[[a,c],[1,0]]
    while n:
        if n&1: R=mm(R,B)
        B=mm(B,B); n>>=1
    return R[1][0]
def lq(D,p):
    a,c=UNIT[D]; e=jac(D%p,p)
    u=lucasU(p-e,a,c,p*p)
    assert u%p==0
    return (u//p)%p
