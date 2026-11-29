# Prop alg (2): numerical check of the holomorphic projection delta = 2t/(1+2t) - lambda_m at the CM points
import cmath,math
def eta_prod(tau):
    q=cmath.exp(2j*math.pi*tau); P=1
    for n in range(1,300): P*=(1-q**n)*(1-q**(2*n))*(1-q**(13*n))*(1-q**(26*n))
    return q,P
def X(tau):
    q=cmath.exp(2j*math.pi*tau); w=q
    for n in range(1,300): w*=((1+q**(13*n))/(1+q**n))**2
    return w/(1-w)**2
def Phi(tau):
    q,P=eta_prod(tau); return q**(7/4)*P/X(tau)**(7/4)
for m,lam in ((3,0.5),(5,0.4)):
    tau=1j*math.sqrt(m/26); h=1e-6
    t=X(tau).real; dt=(X(tau+h)-X(tau-h))/(2*h); dP=(Phi(tau+h)-Phi(tau-h))/(2*h)
    delta=(t/dt)*(2/(tau-tau.conjugate())+dP/Phi(tau))+2*t/(1+2*t)
    print(m,t,delta,2*t/(1+2*t)-lam)
