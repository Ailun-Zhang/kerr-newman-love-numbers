import sys
from extended import *
from spin2 import kerr2
import sympy as sy
z,L,pp=sy.symbols('r L P')
def metric(coeff,m):
    h=mat()
    for l,fields in coeff.items():
        v=[]
        for i in range(6):
            v.append(sum((F(w*W**k*P**p,n,0,-b) for (n,k,b,p),w in fields.get(i,{}).items()),nil))
        h=addmat(h,perturb(l,m,v))
    return h
def curvature(h):
    bg=EF(2,0)
    for i,k in enumerate([base,kerr1(),kerr2()]):bg.put((i,0,0),k)
    for i,v in enumerate(h):bg.put((i,1,0),v)
    C=[]
    for a in range(3):
        t=(a,1,0);g=h[a]
        def dx(p,q,i,j):return g[p][q].diff(i,2).diff(j,2)
        def Rr(i,j):
            u=(dx(1,j,i,1)+dx(i,1,1,j)-dx(1,1,i,j)-dx(i,j,1,1))/2
            w=sum((bg.c1[u][k][1][i]*bg.c2[v][k][1][j]-bg.c1[u][k][1][1]*bg.c2[v][k][i][j] for u,v in splits(t) for k in ii),nil)
            return (u+w).simple()
        C.append([[Rr(i,j) for j in ii] for i in ii])
    return C
def extract(h):
    C=curvature(h)
    # m=2 angular factor D cancels 1/D of b^i b^j, prefactor (r+Bz)^-2/8
    b=[[nil,nil,-D,F(1)],[-D,nil,nil,nil]]
    w=[ri*ri/8,-F(Z,-3)/4,F(3*Z**2,-4)/8]
    def one(n):
        x=sum((C[a][i][j]*b[d][i]*b[e][j]*w[n-a-d-e] for d in (0,1) for e in (0,1) for a in range(n+1-d-e) for i in ii for j in ii),nil)
        p=(F((1+Z)**2)*x*5/32).simple()
        v=sum((sy.Rational(str(q))*2/(i+1)*z**k*L**l*pp**s*(z-2)**(-d) for (k,i,l,s,t,u,d),q in p.expand(True).items() if not i%2),sy.S(0))
        return sy.factor(v)
    return [one(i) for i in range(3)]
