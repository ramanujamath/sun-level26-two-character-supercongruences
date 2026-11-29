from quad import *
import sys
for x0 in (pow(11,-1,P), pow(18,-1,P), 2*pow(7,-1,P)%P, pow(5,-1,P)):
    print(test(x0,300,16)[:2], flush=True)
