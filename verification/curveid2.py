import sys
exec(open('curveid.py').read().replace('print(p,"D mod p','#print(p,"D mod p'))
bad=[]
for p,(D,cmc,c2c,_) in res.items():
    pred=(-p*red(t,p*p)*c2c)%(p*p)
    if D!=pred: bad.append(p)
print("t=",t,": D == -p t ((1+4t)/p) mod p^2 fails at",bad,"of",len(res),"primes")
