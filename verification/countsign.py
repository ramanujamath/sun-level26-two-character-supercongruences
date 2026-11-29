# Obs countsign: point counts choose chi_K chi_g over chi_K
import pickle
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
for fn,K,cm,c2 in (('counts1.pkl',-78,-39,13),('counts2.pkl',-130,-2,5)):
    d=pickle.load(open(fn,'rb')); res=[]
    for p,(N,aT) in sorted(d.items()):
        if leg(K,p)==leg(cm,p): continue
        r=N-(p*p-5*p+18)-aT-p*leg(c2,p)
        res.append((p, r==p*leg(cm,p), r==p*leg(K,p)))
    print(fn,len(res),'chiKchig:',sum(a for _,a,_ in res),'chiK:',sum(b for _,_,b in res),[x for x in res if not x[1]])
