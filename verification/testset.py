# Prop alg discussion: inert test primes separating quadratic characters unramified outside S
import pickle,itertools
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
for fn,K,cm,c2,S in (('counts1.pkl',-78,-39,13,[2,3,5,7,11,13]),('counts2.pkl',-130,-2,5,[2,3,5,7,13,17])):
  d=pickle.load(open(fn,'rb'))
  inert=[p for p in sorted(d) if p not in S and leg(K,p)==-1]
  ok=[p for p in inert if d[p][0]-(p*p-5*p+18)-d[p][1]-p*leg(c2,p)==p*leg(cm,p)]
  ds=[]
  for r in range(len(S)+1):
    for c in itertools.combinations(S,r):
      m=1
      for q in c: m*=q
      ds+=[m,-m]
  ds=[x for x in ds if x!=1]
  need=set(ds); chosen=[]
  while need:
    best=max(ok,key=lambda p: sum(1 for x in need if leg(x,p)==-1))
    cov={x for x in need if leg(x,best)==-1}
    if not cov: print('cannot cover',need); break
    chosen.append(best); need-=cov
  print(fn,'inert',len(inert),'pass',len(ok),'test set',sorted(chosen))
