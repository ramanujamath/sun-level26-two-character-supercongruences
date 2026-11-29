def ratrec(a,m):
    r0,r1=m,a%m; s0,s1=0,1
    while 2*r1*r1>m:
        q=r0//r1; r0,r1=r1,r0-q*r1; s0,s1=s1,s0-q*s1
    return (r1,s1)
def crtfit(vals):
    M=1;R=0
    for q,v in vals:
        t=((v-R)*pow(M,-1,q))%q; R+=M*t; M*=q
    return ratrec(R,M), M
