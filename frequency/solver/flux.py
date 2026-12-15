"""Densitized radial symplectic current of two probe variations."""
from bl import *
def tr_xy(A,B):
    return sum((A[i][j]*B[j][i]for i in ii for j in ii),nil).simple()
def integrand(s,order=1):
    sigma=[r*r,nil,F(-s.X**2*Z**2)]
    det={}
    for i in range(3):
        det[i,0]=sigma[i]
        if not order:continue
        det[i,1]=sum((sigma[d]*tr_xy(s.u[e,0,0],s.g[i-d-e,1,0])/2
                     for d in range(i+1)for e in range(i+1-d)),nil).simple()
    # Densitized contravariant metric, first variation with respect to q.
    S={}; dens={}
    for d in range(3):
        for p in range(order+1):
            S[d,p]=sum((tr_xy(s.u[i,j,0],s.g[d-i,p-j,1])/2
                        for i in range(d+1)for j in range(p+1)),nil).simple()
            Qdens=mat()
            for i,j in pairs:
                r0=sum((det[h,k]*s.u[d-h,p-k,1][i][j]
                        for h in range(d+1)for k in range(p+1)),nil)
                r1=sum((det[h,k]*S[o,b]*s.u[d-h-o,p-k-b,0][i][j]
                        for h in range(d+1)for k in range(p+1)
                        for o in range(d-h+1)for b in range(p-k+1)),nil)
                Qdens[i][j]=Qdens[j][i]=(r0+r1).simple()
            dens[d,p]=Qdens
    return dens
def radial(d1,s2,d,p=1,mu=1):
    total=nil
    for a in range(d+1):
        for b in range(p+1):
            t=d-a,p-b,1
            D0=d1[a,b]
            total+=tr_xy(D0,s2.c2[t][mu])
            total-=sum((D0[mu][i]*s2.ct[t][i] for i in ii),nil)
    return total.simple()
def angle_int(val):
    y=val.simple()
    if not y:return nil
    zz=(y*F(1,0,0,-y.c)).expand(full=True)
    tot=nil
    for (i,j,w,p,t,u,v),c in zz.items():
        if j%2:continue
        assert not v
        tot+=F(c*W**w*P**p*T3**t*N3**u/(j+1),i,0,y.c)
    return tot.simple()
def ward(s1,s2,p=1):
    assert s1.X==s2.X
    assert s1.yp==s2.yp
    assert s1.mq+s2.mq+s1.mp*p==0
    assert s1.yq+s2.yq+s1.yp*p==0
    for d in range(3):
        for i,j in pairs:assert not(s1.g[d,p,0][i][j]-s2.g[d,p,0][i][j]).simple()
    d1=integrand(s1,p);d2=integrand(s2,p)
    out=[]
    for n in range(3):
        a0=radial(d1,s2,n,p);b0=radial(d2,s1,n,p)
        W0=angle_int(a0-b0)
        assert not W0.diff(1,0).simple(),(n,W0)
        out.append(sy.Rational(str(horizon(W0))))
    return out


def projected(s):
    d=transform_cross(s,-16,rotfix={(1,0,1):2*s.X,(1,1,0):2*s.X})
    check=jet(s,d,lo=-14)
    rows=read_cross(s,d)
    def a(j,p,q):return -rows[(j,p,q),'tt',2][0].subs(h,0)/2
    norm=[a(1,p,q) for p,q in ((1,0),(0,1),(1,1))]
    assert a(0,1,0)==a(0,0,1)==1
    assert a(0,1,1)==0
    for p,q in [(1,0),(0,1),(1,1)]:
        for degree in [0,1]:
            for typ,l in [('tt',4),('tw',3),('tw',1)]:
                if l==4 and degree==1 and p+q==2:continue
                assert not rows[(degree,p,q),typ,l][0].subs(h,0),(degree,p,q,typ,l,rows[(degree,p,q),typ,l])
        if p+q==1 and abs(s.m((0,p,q)))==1:
            assert not rows[(2,p,q),'tw',1][0].subs(h,0)
    return check,rows,norm

def verify_bl_current(a,b,expected):
    d,e=integrand(a),integrand(b)
    actual=[]
    for n in range(3):
        c=truncate(radial(d,b,n)-radial(e,a,n),-2)
        w=angle_int(c).simple()
        assert not truncate(w.diff(1,0),-2)
        actual.append(coeffat(w,0))
    assert actual==expected,(actual,expected)

def sample(x,p,q,check_bl=False):
    f=solution(x,p,q,1,1)
    g=solution(x,p,-q-p,1,-2)
    w=ward(f,g)
    a,_,af=projected(f)
    b,_,ar=projected(g)
    if check_bl:verify_bl_current(a,b,w)
    assert af[0]==ar[0] and af[0]+af[1]+ar[1]==0
    r=sy.Rational
    norm=sy.factor(w[2]-af[2]*r(2048,45)*(p+q-r(x,2))
                         -ar[2]*r(512,45)*(q-r(x,4)))
    return [*w,af[2],ar[2],norm]

def linear(x,y,m):
    f=solution(x,0,y,0,m,True)
    g=solution(x,0,-y,0,-m,True)
    return ward(f,g,p=0)
