from quad import *
import itertools, sys
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%P
    return r
def padd(a,b):
    n=max(len(a),len(b)); return [((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%P for i in range(n)]
def trim(a):
    while len(a)>1 and a[-1]==0: a=a[:-1]
    return a
def pdivmod(a,b):
    a=trim(a[:]); b=trim(b); q=[0]*max(1,len(a)-len(b)+1); iv=pow(b[-1],-1,P)
    while len(a)>=len(b) and any(a):
        c=a[-1]*iv%P; k=len(a)-len(b); q[k]=c
        for i,y in enumerate(b): a[i+k]=(a[i+k]-c*y)%P
        a=trim(a)
        if len(a)<len(b) or (len(a)==1 and a[0]==0): break
    return trim(q),trim(a)
def pgcd(a,b):
    a,b=trim(a),trim(b)
    while any(b): a,b=b,pdivmod(a,b)[1]
    iv=pow(a[-1],-1,P); return [x*iv%P for x in a]
def deriv(a): return trim([i*a[i]%P for i in range(1,len(a))] or [0])
def sqfree_decomp(f):
    # Yun
    f=trim(f); out=[]
    g=pgcd(f,deriv(f)); w=pdivmod(f,g)[0]; i=1
    while len(w)>1:
        y=pgcd(w,g); z=pdivmod(w,y)[0]
        if len(z)>1: out.append((i,len(z)-1))
        w=y; g=pdivmod(g,y)[0]; i+=1
    return out
def getA(x0,N=260):
    d,k,lab,v=test(x0,N,14)
    A=[[[0]*(d+1) for _ in range(4)] for _ in range(4)]
    h=pow(2,-1,P)
    for (i,j,e),c in zip(lab,v):
        if i==j: A[i][i][e]=c
        else: A[i][j][e]=c*h%P; A[j][i][e]=c*h%P
    return A
def det(A):
    tot=[0]
    for perm in itertools.permutations(range(4)):
        sgn=1
        for i in range(4):
            for j in range(i+1,4):
                if perm[i]>perm[j]: sgn=-sgn
        t=[1]
        for i in range(4): t=pmul(t,A[i][perm[i]])
        tot=padd(tot,[x*sgn%P for x in t])
    return trim(tot)
if __name__=="__main__":
    for x0 in (pow(11,-1,P), pow(18,-1,P), pow(5,-1,P)):
        A=getA(x0); D=det(A)
        print("deg det",len(D)-1,"sqfree decomposition (mult,deg):",sqfree_decomp(D),flush=True)
