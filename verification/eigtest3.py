import pickle
from hpsolve import Q,C
from fractions import Fraction as Fr
ca,cb,Wa,Wb=pickle.load(open('hpc.pkl','rb'))
Qp,b=pickle.load(open('regframe.pkl','rb'))
Z0=Fr(1,1089); ev=lambda p: sum(Fr(c)*Z0**i for i,c in enumerate(p))
b0,b1,b2=[ev(p) for p in b]; ZQ=Z0*ev(Qp)
def ex(W,c):
    rs=[Fr(1)]
    for k in (1,2,3):
        r=(W[k]/W[0]); f=r.r.limit_denominator(10**25); assert abs(float(r.r-f))<1e-55; rs.append(f)
    cc=c.r.limit_denominator(10**12); assert abs(float(c.r-cc))<1e-50
    e=[cc*x for x in rs]
    t3=e[3]/Z0**3; t2=e[2]/Z0**2-3*e[3]/Z0**3; t1=e[1]/Z0-e[2]/Z0**2+2*e[3]/Z0**3; t0=e[0]
    return [t0-b0*t3, t1-b1*t3, t2-b2*t3, ZQ*t3]
LA=ex(Wa,ca); LB=ex(Wb,cb)
print("sum:",[LA[i]+LB[i] for i in range(4)])
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 1 if r==1 else -1
def mm(A,B,M): return [[sum(A[i][k]*B[k][j] for k in range(4))%M for j in range(4)] for i in range(4)]
for p in (17,19,23,31,47):
    Phi,T,Tinv=pickle.load(open(f'cmPhi_{p}.pkl','rb')); M2=p*p
    for nm,Psi in (("PhiT",mm(Phi,T,M2)),("PhiTinv",mm(Phi,Tinv,M2))):
        res=[]
        for lab,L,ch in (("a",LA,leg(-39,p)),("b",LB,leg(13,p))):
            try: v=[x.numerator*pow(x.denominator,-1,M2)%M2 for x in L]
            except ValueError: res.append((lab,'den')); continue
            vP=[sum(v[k]*Psi[k][j] for k in range(4))%M2 for j in range(4)]
            res.append((lab,ch,all((vP[j]-p*ch*v[j])%M2==0 for j in range(4)),[(vP[j]-p*ch*v[j])%M2 for j in range(4)]))
        print(p,nm,res)
pickle.dump((LA,LB),open('lambdas.pkl','wb'))
print("--- eigenvalue scan")
for p in (17,23,47,19,31):
    Phi,T,Tinv=pickle.load(open(f'cmPhi_{p}.pkl','rb')); M2=p*p; Psi=mm(Phi,T,M2)
    for lab,L in (("a",LA),("b",LB)):
        v=[x.numerator*pow(x.denominator,-1,M2)%M2 for x in L]
        vP=[sum(v[k]*Psi[k][j] for k in range(4))%M2 for j in range(4)]
        ok=[e for e in range(-p+1,p) if all((vP[j]-p*e*v[j])%M2==0 for j in range(4))]
        print(p,lab,"v mod p:",[x%p for x in v]," vPsi/p:",[(x//p)%p if x%p==0 else 'u' for x in vP]," eigen e with vPsi=p e v:",ok, " chars (-39,13):",leg(-39,p),leg(13,p))
