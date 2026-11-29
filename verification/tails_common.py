def zero(): return np.zeros((NZ,SX),dtype=object)
def mul(a,b):
    r=zero()
    for n1 in range(NZ):
        if not a[n1].any(): continue
        for n2 in range(NZ-n1):
            if not b[n2].any(): continue
            r[n1+n2]=(r[n1+n2]+np.convolve(a[n1],b[n2])[:SX])%MOD
    return r
def thz(a): return (a*np.arange(NZ)[:,None])%MOD
def thx(a): return (a*np.arange(SX)[None,:])%MOD
def sig(a):
    r=zero()
    for n in range(NZ):
        if p*n>=NZ: break
        for s in range(SX):
            if a[n,s] and p*s<SX: r[p*n,p*s]=a[n,s]
    return r
H=[Fr(0)]
for k in range(1,3*p): H.append(H[-1]+Fr(1,k))
def md(q): q=Fr(q); return q.numerator*pow(q.denominator,-1,MOD)%MOD
Fp=zero();Ap=zero();Bp=zero()
for n in range(p):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j;c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            Fp[n,s]+=c; Ap[n,s]+=md(c*(4*H[n]-2*H[n-i]-2*H[n-j])); Bp[n,s]+=md(c*(2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])/2)
Fp%=MOD;Ap%=MOD;Bp%=MOD
def ell(Hs,shz,shx):
    return (mul(Fp,sig(Hs))+p*(mul(Ap,sig((thz(Hs)+shz*Hs)%MOD))+mul(Bp,sig((thx(Hs)+shx*Hs)%MOD))))%MOD
def val(a):
    global E
    v=E
    for x in a.flat:
        if x%MOD:
            x=int(x); w=0
            while x%p==0: x//=p; w+=1
            v=min(v,w)
    return v
