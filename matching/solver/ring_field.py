"""Exact compensated/inertial mixed equatorial scalar from the full EF-RW metric.
Signature -+++. B=i a, p=-3 g0/2, q=-g2/2 in M=1 units. Use the sibling's
solved EF equations read-only, then compute independent curvature invariants.
"""
import sys,pathlib,io,contextlib,json
sys.dont_write_bytecode=True
import rw_bridge as rb
from extended import *
from spin2 import kerr2
import sympy as sy
idx=(0,1,3)
g0=(0,0,0);P0=(0,1,0);Q0=(0,0,1)
grades=sorted((i,j,k) for i in range(3) for j in range(2) for k in range(2))
def constant(x):return Jet({g0:x if isinstance(x,F) else F(x)})
class Jet:
    __slots__=('d',)
    def __init__(self,d):
        self.d={k:v.simple() for k,v in d.items() if v}
    def __getitem__(self,k):return self.d.get(k,nil)
    def __add__(self,v):
        if not isinstance(v,Jet):v=constant(v)
        return Jet({k:self[k]+v[k] for k in grades})
    __radd__=__add__
    def __neg__(self):return Jet({k:-v for k,v in self.d.items()})
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return (-self)+v
    def __mul__(self,v):
        if not isinstance(v,Jet):return Jet({k:w*v for k,w in self.d.items()})
        return Jet({k:sum((self[a]*v[b] for a,b in splits(k)),nil) for k in grades})
    __rmul__=__mul__
    def inv(self,base_inv):
        assert not self[g0]*base_inv-1,(self[g0],base_inv)
        out={g0:base_inv}
        for k in grades[1:]:
            out[k]=-base_inv*sum((self[a]*out[b] for a,b in splits(k) if a!=g0),nil)
        j=Jet(out)
        assert not (self*j-1).d
        return j
    def sqrt(self,val,inv):
        assert not self[g0]-val*val,self[g0]
        out={g0:val}
        for k in grades[1:]:
            out[k]=(self[k]-sum((out[a]*out[b] for a,b in splits(k) if a!=g0 and b!=g0),nil))*inv/2
        j=Jet(out)
        assert not (self-j*j).d
        return j
    def diff(self,i):
        return Jet({k:v.diff(i,2*k[2]) for k,v in self.d.items()})
def eq(y):
    """Evaluate on the fixed reflection plane only after all angular derivatives."""
    return F(ctx.from_dict({k:v for k,v in y.p.terms() if k[1]==0}),y.a,0,y.c).simple()
def getmetric(alpha=Q(4,3),beta=Q(16,15),mass=None,extra=None):
    k=(2,1,1)
    if mass is None:mass=4-Q(8,3)*alpha
    pars={(2,1,0):{-1:mass}}
    if extra:pars.update(extra)
    with contextlib.redirect_stdout(io.StringIO()):
        s=prepare(k,mp=0,mq=2,lq=2,alpha0=alpha,beta0=beta,extra=pars)
        modes=finalstep(s,k,show=False)
        h=rb.metric(modes,2)
        for l,value in pars.get(k,{}).items():
            odd=l%2
            fields,_,_=solve(l,odd,{},-6,10,0,{(4 if odd else 0,l+odd,0):value})
            h=addmat(h,perturb(l,2,fields))
        assert not s.residual(k,h)
    return s
def projected(s):
    def jett(v):return Jet({k:eq(v(k)) for k in grades})
    inv=lambda i,j:jett(lambda k:s.u[k][i][j])
    G={(i,j):inv(i,j) for i in idx for j in idx}
    N2=inv(2,2)
    def normal(k,i,j):
        m=s.m(k);v=2
        def h(a,b,d,e):return s.g[k][a][b].diff(d,m).diff(e,m)
        dd=(h(i,v,v,j)+h(v,j,i,v)-h(i,j,v,v)-h(v,v,i,j))/2
        C=sum((s.c1[a][l][v][j]*s.c2[b][l][i][v]-s.c1[a][l][v][v]*s.c2[b][l][i][j] for a,b in splits(k) for l in ii),nil)
        return dd+C
    B={(i,j):N2*jett(lambda k:normal(k,i,j)) for i in idx for j in idx}
    U={(i,j):sum((G[i,k]*B[k,j] for k in idx),constant(0)) for i in idx for j in idx}
    assert not sum(U[i,i] for i in idx).d
    invariant=sum(U[i,j]*U[j,i] for i in idx for j in idx)*Q(1,6)
    L=invariant.sqrt(ri*ri*ri,r*r*r)
    for k in [(1,0,0),(2,0,0)]:assert not L[k]
    d={i:L.diff(i) for i in idx}
    w={i:sum(G[i,j]*d[j] for j in idx) for i in idx}
    nn=sum(d[i]*w[i] for i in idx)
    invnn=nn.inv(F(Q(1,9),9,0,-1))
    Rieman=sum(B[i,j]*w[i]*w[j] for i in idx for j in idx)
    X=-2*(Rieman*invnn+L)
    assert all(not X[i,0,0] for i in range(3)),[X[i,0,0] for i in range(3)]
    return X,L
x,h,pd=sy.symbols('r H P')
def expr(y):
    return sy.factor(sum(sy.Rational(str(w))*x**n*h**k*pd**p/(x-2)**b for (n,j,k,p,t,N,b),w in y.expand(True).items()))
def ring_values(s):
    A,L=projected(s)
    ret=[]
    for i in range(3):
        disp=sum((A[j,1,0].diff(1,0)*L[i-j,0,1]+A[j,0,1].diff(1,2)*L[i-j,1,0] for j in range(i+1)),nil)
        mixed=A[i,1,1]+F(Q(1,3),4)*disp
        ret.append((expr(A[i,0,1]),expr(mixed),expr(A[i,1,0]),expr(L[i,1,0]),expr(L[i,0,1])))
    return ret
def response(res):
    a,b,c=[row[0] for row in res];v,w,z=[row[1] for row in res]
    return sy.factor(-sy.Rational(3,2)*v/a),sy.factor(sy.Rational(3,2)*(z/a-w*b/a**2+v*(b*b/a**3-c/a**2)))
def far(p,depth=6):
    y=sy.Symbol('y')
    Li=-sy.pi**2/6+sum((2*y)**k*(sy.Rational(1,k**2)+h/k) for k in range(1,depth+11))-h**2/2
    return sy.series(p.subs({x:1/y,pd:Li}),y,0,depth).removeO().expand().collect(y)
