"""Time-dependent Einstein equations with a slow-frequency jet and the l=1 constraint."""
from radial import *
import contextlib
import io

grades=sorted((i,j,k) for i in range(3) for j in range(2) for k in range(2))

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

def scaleg(h,x):return [[(x*y).simple() for y in row] for row in h]
def tmg(h):return [[h[i][j] for i in ii] for j in ii]
def product(a,b):
    return [[sum((a[i][p]*b[p][j] for p in ii),nil).simple() for j in ii] for i in ii]
def findrem(h):return {(i,j):h[i][j] for i in ii for j in ii if h[i][j]}

class SpinPair(Series):
    """EF coordinates. Each time derivative lowers the slow degree by one."""
    def __init__(self,x,yp,yq,mp=1,mq=1):
        self.X,self.yp,self.yq=Q(x),Q(yp),Q(yq)
        self.mp,self.mq=mp,mq
        self.lp=self.lq=2
        self.g,self.u,self.c1,self.c2,self.ct,self.modes={},{},{},{},{},{}
        assert not self.residual(O,base)
        assert not self.residual((1,0,0),scaleg(kerr1(),self.X))
        assert not self.residual((2,0,0),scaleg(kerr2(),self.X**2))
    def blank(self):
        return SpinPair(self.X,self.yp,self.yq,self.mp,self.mq)
    def nu(self,k):
        return k[1]*self.yp+k[2]*self.yq
    def deriv(self,table,k,d,*indices):
        b,p,q=k
        if d==0:
            if not b or not self.nu(k):return nil
            z=table[b-1,p,q]
            for i in indices:z=z[i]
            return -z*self.nu(k)
        z=table[k]
        for i in indices:z=z[i]
        return z.diff(d,self.m(k))
    def put(self,k,h):
        self.g[k]=h
        if not any(k):u=baseinv
        else:
            tmp=[[sum((self.g[a][i][s]*self.u[b][s][j] for a,b in splits(k) if any(a) for s in ii),nil) for j in ii] for i in ii]
            u=[[(-sum((baseinv[i][s]*tmp[s][j] for s in ii),nil)).simple() for j in ii] for i in ii]
        self.u[k]=u
        dg=[[[self.deriv(self.g,k,s,i,j) for j in ii] for i in ii] for s in ii]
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
            dd=sum((self.deriv(self.c2,k,s,s,i,j) for s in ii),nil)-self.deriv(self.ct,k,j,i)
            qq=sum((self.ct[a][s]*self.c2[b][s][i][j]-
                    sum((self.c2[a][p][j][s]*self.c2[b][s][i][p] for p in ii),nil)
                    for a,b in splits(k) for s in ii),nil)
            ric[i][j]=ric[j][i]=(dd+qq).simple()
        return ric

def torque(sol,k):
    m=sol.m(k);t=sol.put(k,mat())
    curl=lambda i:t[i][3].diff(2,m)-m*t[i][2]
    return smodes(curl(0)+lapse*curl(1),m).get(1,nil).simple()
def setbeta(sol,kfrom,z):
    c=[nil]*6;c[4]=F(z,-1)
    h=addmat(sol.g[kfrom],perturb(1,sol.m(kfrom),c))
    err=sol.residual(kfrom,h)
    assert not err,(kfrom,err)
def force(sol,k,verbose=True):
    j,a,b=k;k0=(j-1,a,b)
    base=torque(sol,k)
    setbeta(sol,k0,1)
    coef=((torque(sol,k)-base)*r*r).simple()
    base=(base*r*r).simple()
    if verbose:print('constraint',k,'base',base,'coef',coef,flush=True)
    assert coef and coef.p.is_constant() and not (coef.a or coef.b or coef.c)
    assert not base or (base.p.is_constant() and not (base.a or base.b or base.c)),base
    val=-base.p[(0,0,0,0,0,0)]/coef.p[(0,0,0,0,0,0)]
    setbeta(sol,k0,val-1)
    assert not torque(sol,k)
    return val

def kerr3(s):
    if (3,0,0) in s.g:return
    g=mat();g[0][3]=g[3][0]=F(2*s.X**3*Z**2,-3,1)
    assert not s.residual((3,0,0),g)
def complete3(s,p,q,force,verbose=False):
    kerr3(s)
    m=s.m((3,p,q));assert abs(m)==1 and p+q==1
    b=force(s,(3,p,q),verbose)
    y=s.nu((3,p,q))
    assert b==Q(88,15)*s.X*y+Q(10,3)*m*s.X**2,(s.X,y,m,b)
    return b


def solve_spin(s,report=False,linear_only=False):
    """Solve two nonzero azimuthal probes, or a static axis tide and one probe.

    The third-order axial constraint has to precede the mixed second-order solve.
    The last mixed dipole, which cannot affect the reported projections, is zero.
    """
    legs=[(0,1)] if linear_only else [(1,0),(0,1),(1,1)]
    for p,q in legs:
        for j in range(3):
            k=j,p,q
            if p and not q and s.mp==0:
                assert not s.yp
                opts=[{},{1:0,-1:Q(16,15)*s.X},{-1:4*s.X**2}][j]
                s.step(k,lomin=-7,himax=8,external=opts,logmax=2)
                continue
            assert s.m(k)
            if abs(s.m(k))==1 and j:
                assert s.nu(k)
                val=force(s,k,report)
                if j==1 and p+q==1:assert not val
                if j==2 and p+q==1:
                    assert val==Q(4,5)*s.X+2*s.m(k)*s.X**2/s.nu(k)
            if j<2:
                s.step(k,lomin=-7,himax=8,logmax=2,report=report)
            else:
                zstep(s,k,weight=2+int(p+q==2),poles=3,lo=-7,hi=8,show=report)
                if p+q==1 and abs(s.m(k))==1:
                    complete3(s,p,q,force,report)
    return s

def solution(x,p,q,mp,mq,linear_only=False):
    s=SpinPair(x,p,q,mp,mq)
    with contextlib.redirect_stdout(io.StringIO()):
        return solve_spin(s,linear_only=linear_only)
