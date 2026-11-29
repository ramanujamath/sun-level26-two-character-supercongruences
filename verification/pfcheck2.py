import pickle
from math import comb
from fractions import Fraction as Fr
unk,ker,unk2,ker2=pickle.load(open('pfexact.pkl','rb'))
M0=45
Fc={}
for n in range(M0+1):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j; Fc[(s,n)]=Fc.get((s,n),0)+comb(n,i)**2*comb(n,j)**2*comb(s,i)
for name,U,v in (("P1",unk,ker[0]),("P2",unk2,ker2[0])):
    from math import lcm
    L=1
    for c in v: L=lcm(L,c.denominator)
    terms=[(a,b,k,l,int(c*L)) for (a,b,k,l),c in zip(U,v) if c]
    bad=0;cnt=0
    for M in range(M0+1):
        for N in range(2*M+3):
            s=sum(c*(M-l)**a*(N-k)**b*Fc.get((N-k,M-l),0) for (a,b,k,l,c) in terms)
            cnt+=1; bad+= (s!=0)
    print(name,"integer form:",terms)
    print(name,"checked",cnt,"coefficients up to z^%d, nonzero:"%M0,bad)
