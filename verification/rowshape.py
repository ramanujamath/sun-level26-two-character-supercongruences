import subprocess,ast,pickle
for p in (17,19,23,31,47,53):
    _,L,_=pickle.load(open(f'row0_{p}.pkl','rb')); M=p*p
    r=lambda k: (L[k].numerator*pow(L[k].denominator,-1,M)%M) if hasattr(L[k],'numerator') else int(L[k])%M
    lam=(r((0,3))//p)%p; l01=(r((0,1))//p)%p
    res=[]
    for J in range(4):
        out=subprocess.run(['python3','Pfit2.py',str(p),'7',str(J),'thF0,thH0,G1,G2'],capture_output=True,text=True).stdout.strip().split('\n')
        if 'True' not in out[-2]: res.append((J,'inconsistent')); continue
        d=ast.literal_eval(out[-1])
        Fc=[d.get(('thF0',m),0) for m in range(8)]; Hc=[d.get(('thH0',m),0) for m in range(8)]
        g1=d.get(('G1',0),0); g2=sum(v for k,v in d.items() if k[0]=='G2'); g1hi=sum(1 for k in d if k[0]=='G1' and k[1]>0)
        off=(Fc[0]-lam*Hc[0])%p
        prop=all((Fc[m]-lam*Hc[m])%p==0 for m in range(1,8))
        res.append((J,'G1',g1,'G1hi',g1hi,'G2',g2,'Foffset',off,'prop',prop))
    print(p,'lam',lam,'L01/p',l01,res)
