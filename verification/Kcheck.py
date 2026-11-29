from math import comb
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
pts=[((-1,3),-4),((1,4),-22),((1,9),-78),((1,16),-130)]
for (tn,td),d in pts:
    out=[]
    for p in [q for q in range(7,90) if all(q%r for r in range(2,q))]:
        if td%p==0 or (td+2*tn)%p==0: continue
        t=tn*pow(td,-1,p)%p; x=t*pow(1+2*t,-1,p)%p
        T0=sum(comb(n,i)**2*comb(n,j)**2*comb(i+j,i)*pow(x,i+j,p)*pow(t,n,p) for n in range(p) for i in range(n+1) for j in range(n+1))%p
        out.append((p,T0==0,leg(d,p)))
    ok=all((z and l==-1) or ((not z) and l==1) for p,z,l in out if l!=0)
    print((tn,td),d,"T0=0 <=> inert:",ok,[o for o in out if not ((o[1] and o[2]==-1) or ((not o[1]) and o[2]==1))])
