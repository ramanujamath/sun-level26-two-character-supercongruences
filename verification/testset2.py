# Theorem B, character step: every nontrivial quadratic character unramified outside S takes -1 on the test set T
import itertools
def leg(a,p): r=pow(a%p,(p-1)//2,p); return 0 if r==0 else (1 if r==1 else -1)
for name,S,T in (("t0=1/9",[2,3,5,7,11,13],[17,19,23,29,31,37,41]),("t0=1/16",[2,3,5,7,11,13,17],[19,23,29,31,37,41,43,47,53,59,61,67])):
    ds=[]
    for r in range(len(S)+1):
        for c in itertools.combinations(S,r):
            m=1
            for q in c: m*=q
            ds+=[m,-m]
    ds=[d for d in ds if d!=1]
    bad=[d for d in ds if not any(leg(d,p)==-1 for p in T)]
    print(name,"characters:",len(ds),"uncovered:",bad)
