import sys
from fractions import Fraction as Fr
from collections import Counter
from hwbad import HWmat, elem_div
p=int(sys.argv[1]); z=Fr(1,9)
pts,HW,g,M=HWmat(p,Fr(1,11),z,6)
a,b,c=[pts.index(q) for q in ((-1,-1,-1),(-1,-1,0),(-1,-1,1))]
basis=[]
for v in range(len(pts)):
    if v in (a,b,c): continue
    e=[0]*len(pts); e[v]=1; basis.append(e)
for v in (a,c):
    e=[0]*len(pts); e[v]=1; e[b]=1; basis.append(e)
rows=[[sum(e[u]*HW[u][v] for u in range(len(pts)))%M for v in range(len(pts))] for e in basis]
R=[[r[v] for v in range(len(pts)) if v!=b] for r in rows]
print(p,"CM K-block:",dict(Counter(elem_div(R,p,M))),flush=True)
