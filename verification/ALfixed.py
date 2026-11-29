# Prop ALsigns: values of X at the fixed points of W_26, W_13, W_2
import cmath,math
def X(tau):
    q=cmath.exp(2j*math.pi*tau); w=q
    for n in range(1,400): w*=((1+q**(13*n))/(1+q**n))**2
    return w,w/(1-w)**2
k=lambda t:1-2*t-15*t*t-16*t**3
for nm,tau in (("W26",1j/math.sqrt(26)),("W13",-0.5+1j/math.sqrt(52)),("W2",(-5+1j)/26)):
    w,x=X(tau); print(nm,tau,"w",w,"X",x,"1+4X",1+4*x,"k(X)",k(x))
