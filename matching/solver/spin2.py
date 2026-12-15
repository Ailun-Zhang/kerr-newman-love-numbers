from solve import *
def kerr2():
    h=mat()
    h[0][0]=F(2*Z**2,-3)
    h[2][2]=F(-Z**2,0,-1)
    h[3][3]=(1+2*ri*D)*D
    return h
