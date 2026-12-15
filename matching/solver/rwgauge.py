"""Stationary RW projection/repair in ingoing EF. Angular metric Ωzz=1/D, Ωyy=−D."""
from extended import *
def smodes(x,m):
    # maps l -> radial F, exact extraction of monic H_lm Fourier scalars
    p=(x*F(1,0,min(m,0))).simple()
    if not p:return {}
    # avoid large common r-2 poles multiplying all subtracted terms
    c=p.c
    terms=(p*F(1,0,0,-c)).expand(full=True)
    out={}
    while terms:
        d=max(k[1] for k in terms)
        l=abs(m)+d
        v=nil
        for (n,z,w,q,t,s,h),a in list(terms.items()):
            if z!=d:continue
            assert h==0
            v+=F(W**w*P**q*T3**t*N3**s*a,n,0,c)
            for (_,u,*_),cc in H(l,abs(m)).terms():add(terms,(n,u,w,q,t,s,h),-cc*a)
        out[l]=v.simple()
    return out
def harmonic(l,m):return F(H(l,abs(m)),0,max(-m,0))
def lift(x,m):return sum((v*harmonic(l,m) for l,v in x.items()),nil).simple()
def vcoeff(z,y,m):
    div=(D*z).diff(2,m)-m*Di*y
    curl=y.diff(2,m)-m*z
    modes=[]
    for b in (div,curl):
        modes.append({l:-v/(l*(l+1)) for l,v in smodes(b,m).items()})
    return modes
def gradient(b,c,m):
    return ((b.diff(2,m)+m*Di*c).simple(),(m*b+D*c.diff(2,m)).simple())
def lie(h,X,m):
    return [[sum((X[k]*h[i][j].diff(k,0)+h[k][j]*X[k].diff(i,m)+h[i][k]*X[k].diff(j,m)
         for k in ii),nil).simple() for j in ii] for i in ii]
def puregauge(h,m):
    # Solve H + Lie_X g0 in RW gauge.
    tr=D*h[2][2]-Di*h[3][3]
    zz=h[2][2]-Di*tr/2
    zy=h[2][3]
    yy=h[3][3]+D*tr/2
    assert not (yy-D*D*zz)
    dz=(D*zz).diff(2,m)-m*Di*zy-2*zz*Z
    dy=(D*zy).diff(2,m)-m*Di*yy
    b,c=[lift({l:v*ri*ri/(l*(l+1)-2) for l,v in q.items()},m) for q in vcoeff(dz,dy,m)]
    wz,wy=gradient(b,c,m)
    t=lift(vcoeff(h[0][2],h[0][3],m)[0],m)
    rr=lift(vcoeff(h[1][2],h[1][3],m)[0],m)
    Xv=(-rr-r*r*b.diff(1,m)).simple()
    Xr=(-t+lapse*Xv).simple()
    X=[Xv,Xr,(D*wz).simple(),(-Di*wy).simple()]
    g=addmat(h,lie(base,X,m))
    assert not g[2][3] and not (D*g[2][2]+Di*g[3][3]),'angular RW'
    for i in (0,1):
        assert not vcoeff(g[i][2],g[i][3],m)[0],'polar RW'
    return g,X

def scaleg(h,x):return [[(x*y).simple() for y in row] for row in h]
def tmg(h):return [[h[i][j] for i in ii] for j in ii]
def product(a,b):
    return [[sum((a[i][p]*b[p][j] for p in ii),nil).simple() for j in ii] for i in ii]
def findrem(h):return {(i,j):h[i][j] for i in ii for j in ii if h[i][j]}
