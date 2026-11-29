import pickle,subprocess,ast
from fractions import Fraction as Fr
Q,b=pickle.load(open('regframe.pkl','rb'))
from regframe import a
data={}
for p in (17,19,23,31,47):
    out=subprocess.run(['python3','Pfit.py',str(p)],capture_output=True,text=True).stdout.strip().split('\n')[-1]
    d=ast.literal_eval(out); data[p]=[d.get(('thH0',m),0) for m in range(6)]
def sh(P): return [Fr(0)]+list(P)
def pad(P): P=list(P)+[Fr(0)]*6; return P[:6]
cands={'Q':Q,'WQ':sh(Q),'b0':b[0],'b1':b[1],'b2':b[2],'Wb0':sh(b[0]),'Wb1':sh(b[1]),'Wb2':sh(b[2]),'1':[Fr(1)],'W':[0,1],'W2':[0,0,1]}
def rank(vecs,p):
    M=[v[:] for v in vecs]; r=0
    for c in range(6):
        pv=next((i for i in range(r,len(M)) if M[i][c]%p),None)
        if pv is None: continue
        M[r],M[pv]=M[pv],M[r]; iv=pow(M[r][c],-1,p)
        for i in range(len(M)):
            if i!=r and M[i][c]%p:
                f=M[i][c]*iv; M[i]=[(x-f*y)%p for x,y in zip(M[i],M[r])]
        r+=1
    return r
import itertools
m=lambda q,p: Fr(q).numerator*pow(Fr(q).denominator,-1,p)%p
for k in (1,2,3):
    for combo in itertools.combinations(cands,k):
        ok=True
        for p,R in data.items():
            try: V=[[m(c,p) for c in pad(cands[n])] for n in combo]
            except ValueError: ok=False;break
            if rank(V+[R],p)>rank(V,p): ok=False;break
        if ok: print("R in span",combo)
Z0=Fr(1,1089)
for p,R in data.items():
    z=m(Z0,p); v=sum(c*pow(z,i,p) for i,c in enumerate(R))%p
    roots=[r for r in range(p) if sum(c*pow(r,i,p) for i,c in enumerate(R))%p==0]
    qroots=[r for r in range(p) if sum(m(c,p)*pow(r,i,p) for i,c in enumerate(Q))%p==0]
    print(p,"R(Z0)",v,"roots",roots,"Q roots",qroots, "Z0",z)
