import sys
from fractions import Fraction as Fr
from hw2 import g_poly
x=Fr(1,11); z=Fr(int(sys.argv[1]))
sys.argv=sys.argv[1:]
g=g_poly(x); f={q:-z*c for q,c in g.items()}; f[(0,0,0)]=f.get((0,0,0),0)+1
for p in map(int,sys.argv[1:]):
    F={q:c.numerator*pow(c.denominator,-1,p)%p for q,c in f.items()}
    pw=[[pow(a,e%(p-1),p) for e in range(p-1)] for a in range(p)]
    cnt=[]
    for u in range(1,p):
        for v in range(1,p):
            for w in range(1,p):
                s=[0,0,0,0]
                for q,c in F.items():
                    m=c*pw[u][q[0]%(p-1)]*pw[v][q[1]%(p-1)]*pw[w][q[2]%(p-1)]
                    s[0]+=m; s[1]+=q[0]*m; s[2]+=q[1]*m; s[3]+=q[2]*m
                if all(t%p==0 for t in s): cnt.append((u,v,w))
    print(p,"torus singular points over F_p:",cnt,flush=True)
