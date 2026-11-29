from fractions import Fraction as Fr
import itertools
data=[(Fr(1,9),Fr(-9,26),7,1),(Fr(1,16),Fr(-40),1365,181),(Fr(-1,3),Fr(6),28,17),(Fr(1,5),Fr(-10),124,43),(Fr(1),Fr(-10),60,31),(Fr(1,4),Fr(-88),924,337),(Fr(-1),Fr(1),2,1)]
def nullspace(rows):
    A=[r[:] for r in rows]; n=len(A[0]); piv=[]; r=0
    for c in range(n):
        k=next((i for i in range(r,len(A)) if A[i][c]!=0),None)
        if k is None: continue
        A[r],A[k]=A[k],A[r]; pv=A[r][c]; A[r]=[x/pv for x in A[r]]
        for i in range(len(A)):
            if i!=r and A[i][c]!=0: f=A[i][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
        piv.append(c); r+=1
    free=[c for c in range(n) if c not in piv]; out=[]
    for fc in free:
        v=[Fr(0)]*n; v[fc]=Fr(1)
        for i,c in enumerate(piv): v[c]=-A[i][fc]
        out.append(v)
    return out
for name,val in (("c2/A",lambda d:d[1]/d[2]),("c2/B",lambda d:d[1]/d[3]),("c1/B",lambda d:(d[3]-d[1])/d[3]),("c1/A",lambda d:(d[3]-d[1])/d[2])):
    for dp in range(0,4):
        for dq in range(0,4):
            if dp+dq+2>6: continue
            rows=[]
            for d in data:
                t=d[0]; ph=val(d)
                rows.append([t**i for i in range(dp+1)]+[-ph*t**j for j in range(dq+1)])
            ns=nullspace(rows)
            if ns: print(name,"deg P",dp,"deg Q",dq,":",[str(x) for x in ns[0]])
