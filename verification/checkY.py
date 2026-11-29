import pickle
from fractions import Fraction as Fr
from math import comb
unk,ker,unk2,ker2=pickle.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'pfexact.pkl'),'rb'))
ops={'P1':list(zip(unk,ker[0])),'P2':list(zip(unk2,ker2[0]))}
Mx=14
H=[Fr(0)]
for k in range(1,4*Mx): H.append(H[-1]+Fr(1,k))
F={};A={};Gs={}
for n in range(Mx+1):
    for i in range(n+1):
        for j in range(n+1):
            s=i+j; c=comb(n,i)**2*comb(n,j)**2*comb(s,i)
            F[(s,n)]=F.get((s,n),0)+c
            A[(s,n)]=A.get((s,n),0)+c*(4*H[n]-2*H[n-i]-2*H[n-j])
            Gs[(s,n)]=Gs.get((s,n),0)+c*(2*H[s]-3*H[i]-3*H[j]+2*H[n-i]+2*H[n-j])
def apply(op,ser,dz=0,dx=0):
    # sum c * x^k z^l * th_z^a th_x^b acting; with derivative-of-log modification:
    # mode dz: replace th_z^a by a*th_z^(a-1); mode dx: th_x^b by 2b th_x^(b-1)
    out={}
    for (a,b,k,l),c in op:
        if not c: continue
        if dz:
            if a==0: continue
            mult=a; a2,b2=a-1,b
        elif dx:
            if b==0: continue
            mult=2*b; a2,b2=a,b-1
        else: mult=1; a2,b2=a,b
        for (s,n),v in ser.items():
            key=(s+k,n+l); out[key]=out.get(key,0)+c*mult*n**a2*s**b2*v
    return out
for name,op in ops.items():
    PF=apply(op,F); PA=apply(op,A); PFz=apply(op,F,dz=1); PG=apply(op,Gs); PFx=apply(op,F,dx=1)
    bad1=[k for k in set(PA)|set(PFz) if k[1]<=Mx and PA.get(k,0)+PFz.get(k,0)!=0]
    bad2=[k for k in set(PG)|set(PFx) if k[1]<=Mx and PG.get(k,0)+PFx.get(k,0)!=0]
    bad0=[k for k in PF if k[1]<=Mx and PF[k]!=0]
    print(name,"P F=0:",not bad0," P Y1=0:",not bad1," P Yx=0:",not bad2, sorted(bad1)[:4], sorted(bad2)[:4])
