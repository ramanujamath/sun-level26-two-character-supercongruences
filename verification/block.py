from trunc import S, primes, jac
def W(A,B,x,m,N,M):
    xi=pow(x,-1,M); mi=pow(m,-1,M); out=[0]; s=0
    for k in range(N):
        s=(s+(A*k+B)*S(k,xi,M)*pow(mi,k,M))%M; out.append(s)
    return out   # out[n] = sum_{k<n}
for name,(A,B,x,m,c1,c2,bad) in {'1':(7,1,11,9,-39,13,{2,3,11,13}),'2':(1365,181,18,16,-2,5,{2,3,5,13})}.items():
    for p in [q for q in primes(23) if q not in bad]:
        for n in (2,3):
            M=p**(3+2)  # need p^2 * (pn)^2 divisibility test: check v_p of block expression
            s=W(A,B,x,m,p*n,M)
            res=[]
            for eps in (1,-1):
                d=(s[p*n]-eps*p*s[n])%M
                v=0
                while d%p==0 and v<5: d//=p; v+=1
                res.append((eps,v))
            print(name,"p=",p,"n=",n,"chi1,chi2=",jac(c1%p,p),jac(c2%p,p),"v_p(block - eps p small) for eps=±1:",res, flush=True)
