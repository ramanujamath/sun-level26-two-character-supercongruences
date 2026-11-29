import pickle
from fractions import Fraction as Fr
class C:
    __slots__=("r","i")
class Q:  # exact gaussian rationals
    def __init__(s,r,i=Fr(0)): s.r=Fr(r); s.i=Fr(i)
    def __add__(a,b): return Q(a.r+b.r,a.i+b.i)
    def __sub__(a,b): return Q(a.r-b.r,a.i-b.i)
    def __mul__(a,b): return Q(a.r*b.r-a.i*b.i,a.r*b.i+a.i*b.r)
    def __truediv__(a,b):
        n=b.r*b.r+b.i*b.i; return Q((a.r*b.r+a.i*b.i)/n,(a.i*b.r-a.r*b.i)/n)
    def c(s): return complex(float(s.r),float(s.i))
def toQ(x,P): return Q(Fr(x.r,1<<P),Fr(x.i,1<<P))
def solve(A,B):  # solve X A = B for X (rows), A,B 4x4 lists of Q  -> X = B A^{-1}
    n=4
    # compute A^{-1} by Gauss-Jordan
    M=[A[i][:]+[Q(1 if i==j else 0) for j in range(n)] for i in range(n)]
    for c in range(n):
        p=max(range(c,n),key=lambda r:abs(M[r][c].c())); M[c],M[p]=M[p],M[c]
        pv=M[c][c]; M[c]=[x/pv for x in M[c]]
        for r in range(n):
            if r!=c:
                f=M[r][c]; M[r]=[x-f*y for x,y in zip(M[r],M[c])]
    Ai=[row[n:] for row in M]
    return [[sum((B[i][k]*Ai[k][j] for k in range(n)),Q(0)) for j in range(n)] for i in range(n)]
def load(w):
    basis=pickle.load(open('hp_basis.pkl','rb')); out,P=pickle.load(open(f'hp_loop{w}.pkl','rb'))
    A=[[toQ(v,P) for v in b] for b in basis]; B=[[toQ(v,P) for v in o] for o in out]
    return solve(A,B)
if __name__=="__main__":
    import sys
    for w in sys.argv[1:]:
        M=load(w)
        tr=sum((M[i][i] for i in range(4)),Q(0))
        print(w,"trace-2 =",float(tr.r-2),float(tr.i))
        pickle.dump(M,open(f'hpM{w}.pkl','wb'))
