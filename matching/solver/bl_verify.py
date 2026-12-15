"""Check the normalized Boyer-Lindquist metric against every 4D Ricci equation.
A separate decaying mass quadrupole is kept as an exterior EFT boundary datum.
"""
import types
from blmap import *
from ring_tests import coeff
def sol_bl(s,lo=-14,quiet=False):
    data,_=blfields(s,lo=lo)
    inv0=mat()
    inv0[0][0]=-F(1,1,0,-1);inv0[1][1]=lapse
    inv0[2][2]=ri*ri*D;inv0[3][3]=-ri*ri*Di
    put=types.FunctionType(EF.put.__code__,{**EF.put.__globals__,'baseinv':inv0})
    ev=EF(0,2)
    total=0;first=0
    for key in grades:
        err=put(ev,key,data[key])
        for i,j in pairs:
            # Test through at least k=-5-p for a row with p angular indices removed.
            leading=truncate(err[i][j],-8+int(i>1)+int(j>1))
            assert not leading,(key,i,j,leading)
            total+=1
        if not quiet:print('BL vacuum checked',key,flush=True)
    def m2(j,n):
        tmp=smodes(data[j,1,1][0][0],2)
        return sy.factor(pm_metric(tmp.get(2,nil)).coeff(x,n))
    shift=-m2(1,2)/2
    resp=sy.factor(m2(2,-3)-shift*pm_metric(smodes(data[1,0,1][0][0],2)[2]).coeff(x,-3))
    assert resp.expand().coeff(h)==-sy.Rational(1024,45)
    print('checks',total,'r^2 growth removed B',shift,'mass coefficient/-4',sy.expand(-resp/4),flush=True)
    return data,resp
def decayer():
    # Exact unit decaying h_tt in Schwarzschild BL radial RW gauge.
    # H=5/8 Delta Q2''(r-1), K=H+5/4 Q2'(r-1), with the real exterior branch.
    y=r-1;dv=r*(r-2);iv=F(1,-1,0,-1)
    LL=F(W-T3)
    Hf=Q(5,8)*(Q(3,2)*dv*LL-3*y+2*y*iv)
    Kf=Hf+Q(5,4)*(Q(3,2)*y*LL-(3*y*y-1)*iv/2-F(Q(3,2)))
    return perturb(2,2,[lapse*Hf,-Hf,2*Hf*F(1,1,0,-1),Kf,nil,nil])
def exterior(alpha=0):
    s=getmetric(alpha=alpha)
    A,_=projected(s)
    k=2,1,1
    old=F.diff
    def newdiff(self,j,m):
        if j!=1:return old(self,j,m)
        return old(self,j,m)+F((1-P)*self.p.derivative(4),self.a,self.b,self.c-1)
    # T3 is an unused formal variable here. Temporarily use it as log((r-2)/2).
    F.diff=newdiff
    try:
        err=s.residual(k,addmat(s.g[k],scaleg(decayer(),Q(64))))
        assert not err,err
        P1,_=projected(s)
    finally:F.diff=old
    out=P1[k]-A[k]
    H2=h-sum(sy.Rational(2**i,i)*x**(-i) for i in range(1,14))
    tt=sum(sy.Rational(str(v))*x**n*h**i*H2**t/(x-2)**j for (n,m,i,p,t,u,j),v in out.expand(True).items())
    W0=sy.factor(sy.Rational(3,2)*tt/expr(A[0,0,1]))
    I=sy.factor((1-2/x)**2*W0)
    print('unit C changes',coeff(W0),coeff(I),flush=True)
    assert coeff(W0)==-48 and coeff(I)==-48
if __name__=='__main__':
    data,coef=sol_bl(getmetric(alpha=0))
    assert sy.expand(coef/64+sy.Rational(1414451,2083725)+sy.Rational(16,45)*h)==0
    exterior()

