import pickle, subprocess, sys
from fractions import Fraction as Fr
exec(open('cmfrob2.py').read().split("base={(0,0)")[0].replace("fn=sys.argv[1]","fn='contrib_47_xl.pkl'"))
p_,L,_=pickle.load(open('row0_47.pkl','rb'))
M2=p*p
def m2(x): return x.numerator*pow(x.denominator,-1,M2)%M2
res={}
for y in range(p):
    LL=dict(L); LL[(0,1)]=Fr(y*p); LL[(1,2)]=Fr(y*p*p)
    cur=comb(LL)
    pickle.dump((p,LL,[[m2(x) for x in r] for r in cur]),open('row0_47.pkl','wb'))
    out=subprocess.run(['python3','cmeval.py','47'],capture_output=True,text=True).stdout
    line=[l for l in out.splitlines() if l.startswith('Phi*T charpoly')][0]
    res[y]=line.split(':')[1].strip()
    if '62,' in line.split(':')[1].replace(' ','').replace('[1,','',1)[:4]: pass
print({y:r for y,r in res.items() if r.startswith('[1, 62') or y in (0,1,2)})
print("y giving X^3 coeff 62:",[y for y,r in res.items() if r.startswith('[1, 62,')])
