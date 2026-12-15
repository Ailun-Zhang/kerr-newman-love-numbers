"""Gauge map of the all-component retarded EF metric onto static BL-RW fields.
Signature -+++, B=ia, y=i phi. Explicit series in p=-3 g0/2, q=-g2/2.
Apply radial coordinate and azimuthal expansion; eliminate mixed polar and
angular tracefree pure gauges in increasing order, retaining the free scalars.
"""
from ring_field import *
from rwgauge import smodes,vcoeff,gradient,lift,product,tmg,scaleg,findrem
from bridge_gauge import lie_mn
def truncate(f,lo=-15):
    # Large-r power expansion, keeping exact W=ln(r/2) and P=Li2(1-r/2).
    if not f:return nil
    pp=f.p;h=f.c
    terms={}
    for (n,j,w,p,t,u),v in pp.terms():
        k=n+f.a+h
        if k<lo:continue
        alpha=v
        for i in range(k-lo+1):
            ix=(k-i-lo,j,w,p,t,u)
            terms[ix]=terms.get(ix,Q(0))+alpha
            alpha=alpha*(-2)*(h-i)/(i+1)
            if not alpha:break
    return F(ctx.from_dict(terms),lo,f.b).simple()
def intfar(f,lo):
    d=truncate(f,lo).expand()
    ans=nil
    for (n,j,w),v in d.items():
        assert not j
        if n==-1:
            ans+=F(v*W**(w+1)/(w+1))
        else:
            for k in range(w+1):
                ans+=F(Q((-1)**k*math.factorial(w),math.factorial(w-k)*(n+1)**(k+1))*v*W**(w-k),n+1)
    assert not (truncate(ans.diff(1,0)-f,lo)).simple()
    return ans.simple()
def truncg(g,lo):
    return [[truncate(g[i][j],lo) for j in ii] for i in ii]
def sumg(*fields):
    return [[sum((h[i][j] for h in fields),nil).simple() for j in ii] for i in ii]
def to_bl(g,lo):
    J=[mat() for _ in range(3)]
    for i in ii:J[0][i][i]=F(1)
    J[0][0][1]=F(1,1,0,-1)
    J[1][3][1]=F(1,-1,0,-1)
    J[2][0][1]=F(2,-1,0,-2)
    phase=sum((F(-Q(2**(k-1),k),-k) for k in range(1,-lo+8)),nil)
    h={}
    for k in grades:
        z,p,q=k
        v=[F(1),2*q*phase,2*q*phase*phase]
        blocks=[scaleg(product(tmg(J[i]),product(g[z-i-j-b,p,q],J[j])),v[b])
                for i in range(z+1) for j in range(z+1-i) for b in range(z+1-i-j)]
        h[k]=truncg(sumg(*blocks),lo)
    return h
def repair(h,m,lo):
    tr=D*h[2][2]-Di*h[3][3]
    hzz=h[2][2]-Di*tr/2
    hzy=h[2][3];hyy=h[3][3]+D*tr/2
    dz=(D*hzz).diff(2,m)-m*Di*hzy-2*hzz*Z
    dy=(D*hzy).diff(2,m)-m*Di*hyy
    u,v=[lift({l:x*ri*ri/(l*(l+1)-2) for l,x in q.items()},m) for q in vcoeff(dz,dy,m)]
    px,ax=vcoeff(h[0][2],h[0][3],m)
    pr,ar=vcoeff(h[1][2],h[1][3],m)
    if m==0 and 1 in ar:
        v+=intfar(-ar[1]*ri*ri,lo)*F(H(1,m))
    zz,yy=gradient(u,v,m)
    xt=lift(px,m)*F(1,1,0,-1)
    xr=-lapse*(lift(pr,m)+r*r*u.diff(1,m))
    if m==0:
        mono=smodes(tr,m).get(0,nil)
        xr-=mono*ri/4
        if h[0][1]:xt+=intfar(smodes(h[0][1],m).get(0,nil)*F(1,1,0,-1),lo)
    return [truncate(z,lo) for z in [xt,xr,D*zz,-Di*yy]]
def blfields(obj,lo=-17,check=True):
    data=to_bl(obj.g,lo)
    shifts={}
    for p,q in ((1,0),(0,1),(1,1)):
        for b in range(3):
            k=b,p,q;m=2*q
            xi=repair(data[k],m,lo)
            shifts[k]=xi
            for j in grades:
                left=tuple(x-y for x,y in zip(j,k))
                if min(left)<0:continue
                patch=lie_mn(data[left],xi,m,left[2]*2)
                data[j]=truncg(addmat(data[j],patch),lo)
            if check:
                h=data[k]
                for val in [h[2][3],D*h[2][2]+Di*h[3][3]]:
                    assert not truncate(val,lo+5)
                for i in [0,1]:
                    for val in vcoeff(h[i][2],h[i][3],m)[0].values():
                        assert not truncate(val,lo+5)
    return data,shifts
def pm_metric(f):
    y=sy.Symbol('y')
    return sy.expand(far(expr(f),9).subs(y,1/x))

