from verify import tsum, rep, jac, primes
for p in [5,7,11]+[q for q in primes(200) if q>13]:
    M=p*p
    w=(tsum(1365,181,18,16,p) - p*(221*jac(-2%p,p)-40*jac(5,p)))%M
    if w: print("weighted fails",p)
    s=tsum(0,1,18,16,p)
    for a,b in ((1,130),(2,65),(5,26),(10,13)):
        x=rep(p,a,b)
        if x is not None:
            if (s-(4*a*x*x-2*p))%M: print("unweighted fails",p,a,b,x)
            break
    else:
        if jac(-130%p,p)==-1 and s%M: print("zero fails",p)
