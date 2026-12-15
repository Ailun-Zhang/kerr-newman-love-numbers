"""Independent far-region transformation and Ricci verification in BL-RW gauge."""
from driven import *
import types
import sympy as sy
h=sy.Symbol('H')
def lie_mn(h,X,m,n):
    return [[sum((X[k]*h[i][j].diff(k,n)+h[k][j]*X[k].diff(i,m)+h[i][k]*X[k].diff(j,m)
         for k in ii),nil).simple() for j in ii] for i in ii]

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

def p_integral(v,lo):
    s=truncate(v,lo)
    if not s or not s.p.degrees()[3]:
        return intfar(v,lo)
    assert s.p.degrees()[3]==1 and not s.p.degrees()[4] and not s.p.degrees()[5]
    t=F(s.p.derivative(3),s.a,s.b,s.c)
    aux=intfar(t,lo)
    ans=aux*F(P)+intfar(s-t*F(P)+aux*F(W,0,0,-1),lo)
    assert not truncate(ans.diff(1,0)-s,lo)
    return ans.simple()

def lag_time(h,xi,q,qh):
    term=lambda i,j:sum((h[a][j]*xi[a] for a in ii),nil) if i==0 else nil
    return [[-(qh*xi[0]*h[i][j]+q*(term(i,j)+term(j,i))) for j in ii] for i in ii]

def nu(s,k):
    return s.nu(k)
def to_bl_cross(s0,lo):
    J=[mat() for _ in range(3)]
    for i in ii:J[0][i][i]=F(1)
    J[0][0][1]=F(1,1,0,-1)
    J[1][3][1]=F(s0.X,-1,0,-1)
    J[2][0][1]=F(2*s0.X**2,-1,0,-2)
    L=sum((F(-Q(2**k,k),-k) for k in range(1,-lo+9)),nil)
    hist={}
    for k in grades:
        z,p,q=k
        phase=s0.m(k)*s0.X*L/2-nu(s0,k)*(r+F(2*W)+2*L)
        v=[F(1),phase,phase*phase/2]
        blocks=[scaleg(product(tmg(J[i]),product(s0.g[z-i-j-b,p,q],J[j])),v[b])
                for i in range(z+1) for j in range(z+1-i) for b in range(z+1-i-j)]
        hist[k]=truncg(sumg(*blocks),lo)
    return hist
def repair_cross(h,m,lo,extra=0):
    xi=repair(h,m,lo)
    if abs(m)==1:
        ar=vcoeff(h[1][2],h[1][3],m)[1].get(1,nil)
        if ar or extra:
            b=(p_integral(-ar*ri*ri,lo)+F(extra))*harmonic(1,m)
            xi[2]+=b*m
            xi[3]-=b.diff(2,m)
    return xi
def transform_cross(s0,lo=-14,check=True,rotfix=None):
    data=to_bl_cross(s0,lo)
    for p,q in ((1,0),(0,1),(1,1)):
        for b in range(3):
            k=b,p,q;m=s0.m(k)
            xi=repair_cross(data[k],m,lo,(rotfix or {}).get(k,0))
            for j in grades:
                left=tuple(x-y for x,y in zip(j,k))
                if min(left)<0:continue
                patch=lie_mn(data[left],xi,m,s0.m(left))
                data[j]=truncg(addmat(data[j],patch),lo)
                if j[0]<2:
                    z=(j[0]+1,j[1],j[2])
                    aux=lag_time(data[left],xi,nu(s0,k),nu(s0,left))
                    data[z]=truncg(addmat(data[z],aux),lo)
            if check:
                h0=data[k]
                for val in [h0[2][3],D*h0[2][2]+Di*h0[3][3]]:
                    assert not truncate(val,lo+5),(k,val)
                for i in [0,1]:
                    for val in vcoeff(h0[i][2],h0[i][3],m)[0].values():
                        assert not truncate(val,lo+5)
                if abs(m)==1:assert not truncate(vcoeff(h0[1][2],h0[1][3],m)[1].get(1,nil),lo+5)
    return data

def coeffat(val,n):
    if not val:return sy.S.Zero
    ans=sy.S.Zero
    for (power,j,k,p,t,m,b),u in val.expand(full=True).items():
        assert not j and not t and not m and not b and p<=1,(power,j,k,p,t,m,b)
        if power<n: continue
        d=power-n
        if not p and d:continue
        factor=sy.Rational(str(u))*h**k
        if p:
            factor*=(-sy.pi**2/6-h*h/2) if not d else (2**d*(sy.Rational(1,d**2)+h/d))
        ans+=factor
    return sy.expand(ans)

def read_cross(s,data,report=False):
    rows={}
    for p,q in [(1,0),(0,1),(1,1)]:
        for j in range(3):
            k=j,p,q;m=s.m(k)
            field=data[k]
            tt=smodes(field[0][0],m);tw=vcoeff(field[0][2],field[0][3],m)[1]
            for typ,tgt in [('tt',2),('tw',1),('tw',3),('tt',4)]:
                sl=tt if typ=='tt' else tw
                v=sl.get(tgt,nil);grow=coeffat(v,tgt+int(typ=='tw'))
                dec=coeffat(v,-tgt-1+int(typ=='tw'))
                if report and (grow or dec):print(k,typ,tgt,grow,dec)
                rows[k,typ,tgt]=(grow,dec)
    return rows

def jet(s,d,lo=-12):
    inv=mat()
    inv[0][0]=-F(1,1,0,-1);inv[1][1]=lapse;inv[2][2]=ri*ri*D;inv[3][3]=-ri*ri*Di
    op=types.FunctionType(SpinPair.put.__code__,{**SpinPair.put.__globals__,'baseinv':inv})
    check=s.blank()
    check.mp=s.mp
    for k in grades:
        R=op(check,k,d[k])
        for i,j in pairs:
            rem=truncate(R[i][j],lo+7+int(i>1)+int(j>1))
            assert not rem,(k,i,j,rem)
    return check
def convert(s):
    d=transform_cross(s,-16,rotfix={(1,0,1):2*s.X,(1,1,0):2*s.X})
    return jet(s,d)
