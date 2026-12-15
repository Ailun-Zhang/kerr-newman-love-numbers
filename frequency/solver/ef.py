"""Exact stationary vacuum Einstein recursion in ingoing (v,r,z=cos(theta),y=i phi).
Fields in a fixed Fourier sector have the common factor exp(m y) D^(m/2), D=1-z².
Perturbative indices are (slow degree, anchor degree, probe degree). M=1.
Ring Q[r,1/r,z,1/D,log(r/2),Li2(1-r/2),Li3(1-r/2),N,1/(r-2)].
The solution basis must be regular at r=2. N is the primitive of W²/(r−2) vanishing there.
All FLINT operations use a single thread. See the companion brief for assumptions.
"""
import sys, itertools, time, math
from pathlib import Path
import flint as f
f.ctx.threads=1
from functools import lru_cache
Q=f.fmpq
ctx=f.fmpq_mpoly_ctx.get(('r','z','w','p','t','n'))
R,Z,W,P,T3,N3=ctx.gens()
DD=1-Z**2
one=R**0
zero=0*one
@lru_cache(None)
def scale(a,b,c=0): return R**a * DD**b * (R-2)**c
class F:
    """p r^a (1-z²)^b. The Fourier factor is implicit."""
    __slots__=('p','a','b','c')
    def __init__(self,p=0,a=0,b=0,c=0):
        self.p=p if isinstance(p,f.fmpq_mpoly) else one*p
        self.a,self.b,self.c=a,b,c
    def __bool__(self): return bool(self.p)
    def __neg__(self): return F(-self.p,self.a,self.b,self.c)
    def __add__(self,y):
        if not isinstance(y,F): y=F(y)
        if not self: return y
        if not y: return self
        a,b,c=min(self.a,y.a),min(self.b,y.b),min(self.c,y.c)
        return F(self.p*scale(self.a-a,self.b-b,self.c-c)+y.p*scale(y.a-a,y.b-b,y.c-c),a,b,c)
    __radd__=__add__
    def __sub__(self,y): return self+(-y)
    def __rsub__(self,y): return (-self)+y
    def __mul__(self,y):
        if not self: return nil
        if not isinstance(y,F): return F(self.p*y,self.a,self.b,self.c)
        if not y: return nil
        return F(self.p*y.p,self.a+y.a,self.b+y.b,self.c+y.c)
    __rmul__=__mul__
    def __truediv__(self,y): return F(self.p/y,self.a,self.b,self.c)
    def __repr__(self): return f'({self.p}) r^{self.a}D^{self.b}(r-2)^{self.c}'
    def diff(self,j,m):
        if j==0 or not self: return nil
        if j==1:
            x=F(R*self.p.derivative(0)+self.a*self.p+self.p.derivative(2),self.a-1,self.b,self.c)
            y=F(self.c*self.p-W*self.p.derivative(3)+P*self.p.derivative(4)+W**2*self.p.derivative(5),self.a,self.b,self.c-1)
            return x+y
        if j==2: return F(DD*self.p.derivative(1)-(2*self.b+m)*Z*self.p,self.a,self.b-1,self.c)
        if j==3: return self*m
        raise ValueError
    def expand(self,full=False):
        if not self: return {}
        if self.b>=0: p=self.p*scale(0,self.b)
        else: p,rem=divmod(self.p,scale(0,-self.b));assert not rem,(self,rem)
        if full: return {(i+self.a,j,k,q,t,n,-self.c):v for (i,j,k,q,t,n),v in p.terms()}
        assert self.c==0 and p.degrees()[3:]==(0,0,0), (self,p.degrees())
        return {(i+self.a,j,k):v for (i,j,k,q,t,n),v in p.terms()}
    def simple(self):
        if not self: return nil
        p,a,b,c=self.p,self.a,self.b,self.c
        while a<0:
            q,rem=divmod(p,R)
            if rem: break
            a+=1;p=q
        while b<0:
            q,rem=divmod(p,DD)
            if rem: break
            b+=1;p=q
        while c<0:
            q,rem=divmod(p,R-2)
            if rem: break
            c+=1;p=q
        return F(p,a,b,c)
nil=F()
r=F(1,1)
ri=F(1,-1)
D=F(1,0,1)
Di=F(1,0,-1)
lapse=1-2*ri
ii=range(4)
pairs=[(i,j) for i in ii for j in ii if i<=j]
def mat(): return [[nil]*4 for _ in ii]
def addmat(a,b):
    return [[(a[i][j]+b[i][j]).simple() for j in ii] for i in ii]
base=mat()
base[0][0]=-lapse
base[0][1]=base[1][0]=F(1)
base[2][2]=r*r*Di
base[3][3]=-r*r*D
baseinv=mat()
baseinv[0][1]=baseinv[1][0]=F(1)
baseinv[1][1]=lapse
baseinv[2][2]=ri*ri*D
baseinv[3][3]=-ri*ri*Di
def kerr1():
    h=mat()
    # g_{v phi}=-2aD/r, g_{r phi}=-a D, y=i phi, derivative w.r.t i a
    h[0][3]=h[3][0]=2*ri*D
    h[1][3]=h[3][1]=D
    return h
@lru_cache(None)
def H(l,m):
    assert 0<=m<=l
    # monic multiple of d^m P_l/dz^m
    p=Z**(l-m)
    for k in range(l-m-2,-1,-2):
        p-=Z**k*p[(0,k+2,0,0,0,0)]*Q((k+1)*(k+2),(l-m-k)*(l+m+k+1))
    return p
def perturb(l,m,c):
    # c=(A,B,C,K,U,V), Y=h_l(z)D^(m/2)e^{my}, X_A=(mY/D,D det_z Y)
    t=F(H(l,abs(m)),0,max(-m,0)); tz=t.diff(2,m)
    A,B,C,K,U,V=c
    g=mat()
    g[0][0]=A*t
    g[0][1]=g[1][0]=B*t
    g[1][1]=C*t
    g[2][2]=K*t*r*r*Di
    g[3][3]=-K*t*r*r*D
    for i,odd in enumerate((U,V)):
        g[i][2]=g[2][i]=odd*t*m*Di
        g[i][3]=g[3][i]=odd*D*tz
    return g
@lru_cache(None)
def splits(k):
    return [(a,tuple(x-y for x,y in zip(k,a))) for a in itertools.product(*(range(i+1) for i in k))]
O=(0,0,0)
class EF:
    """Series inverse, Levi-Civita connection, Ricci tensor evaluated recursively."""
    def __init__(self,mp=1,mq=1):
        self.mp,self.mq=mp,mq
        self.g,self.u,self.c1,self.c2,self.ct={},{},{},{},{}
        assert not self.residual(O,base)
    def m(self,k):return self.mp*k[1]+self.mq*k[2]
    def put(self,k,h):
        m=self.m(k)
        self.g[k]=h
        if not any(k): u=baseinv
        else:
            # inverse coefficient g^{-1}_{[k]}= -g0^{-1} sum_{a>0} g_a g^{-1}_{k-a}
            tmp=[[sum((self.g[a][i][s]*self.u[b][s][j] for a,b in splits(k) if any(a) for s in ii),nil) for j in ii] for i in ii]
            u=[[(-sum((baseinv[i][s]*tmp[s][j] for s in ii),nil)).simple() for j in ii] for i in ii]
        self.u[k]=u
        dg=[[[h[i][j].diff(s,m) for j in ii] for i in ii] for s in ii]
        c1=[mat() for _ in ii]
        for s in ii:
            for i,j in pairs:
                c1[s][i][j]=c1[s][j][i]=((dg[i][j][s]+dg[j][i][s]-dg[s][i][j])/2).simple()
        self.c1[k]=c1
        c=[mat() for _ in ii]
        for s in ii:
            for i,j in pairs:
                c[s][i][j]=c[s][j][i]=sum((self.u[a][s][p]*self.c1[b][p][i][j] for a,b in splits(k) for p in ii),nil).simple()
        self.c2[k]=c
        ct=[sum((c[s][i][s] for s in ii),nil).simple() for i in ii]
        self.ct[k]=ct
        ric=mat()
        for i,j in pairs:
            dd=sum((c[s][i][j].diff(s,m) for s in ii),nil)-ct[i].diff(j,m)
            qq=sum((self.ct[a][s]*self.c2[b][s][i][j]-
                    sum((self.c2[a][p][j][s]*self.c2[b][s][i][p] for p in ii),nil)
                    for a,b in splits(k) for s in ii),nil)
            ric[i][j]=ric[j][i]=(dd+qq).simple()
        return ric
    def residual(self,k,h):
        return {(i,j):v for i,row in enumerate(self.put(k,h)) for j,v in enumerate(row) if j>=i and v}

def proj(ric,m,full=False):
    """Scalar components, scalar trace, divergence & curl of mixed components."""
    c=[ric[0][0],ric[0][1],ric[1][1],D*ric[2][2]-Di*ric[3][3]]
    for i in (0,1):
        c.extend([(D*ric[i][2]).diff(2,m)-m*Di*ric[i][3],ric[i][3].diff(2,m)-m*ric[i][2]])
    out={}
    for j,p in enumerate(c):
        # triangular angular decomposition
        v=(p*F(1,0,min(m,0))).simple().expand(full)
        while v:
            deg=max(key[1] for key in v)
            l=deg+abs(m)
            w=out.setdefault(l,{})
            for (a,n,b,*extra),coef in list(v.items()):
                if n!=deg: continue
                w[(j,a,b,*extra)]=coef
                for (_,u,*_),cc in H(l,abs(m)).terms():
                    key=(a,u,b,*extra)
                    new=v.get(key,0)-cc*coef
                    if new: v[key]=new
                    else: v.pop(key,None)
    return out
