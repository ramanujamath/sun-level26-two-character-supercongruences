import pickle
from hpsolve import Q, C
from fractions import Fraction as Fr
ds,c=pickle.load(open('hpcart.pkl','rb'))
lam=[Q(1)]+[Q(1)/c[0][j] for j in (1,2,3)]   # c'_{1j}=1
cp=[[c[i][j]*lam[j]/lam[i] for j in range(4)] for i in range(4)]
for i in range(4): print([f"{cp[i][j].c():.12g}" for j in range(4)])
pickle.dump((ds,lam),open('hpQ.pkl','wb'))
