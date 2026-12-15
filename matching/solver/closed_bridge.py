"""Compare ring solution against the exact rational + atanh projected master.
Use the full EF-RW fields and the explicit nonlinear first-gauge correction.
The closed master fixes the independent decayer but is not the whole metric.
"""
from ring_field import *
from bridge_gauge import change
from bl_verify import decayer,scaleg
from ring_tests import coeff
from pathlib import Path
def loadclosed():
    import json
    file=Path(__file__).resolve().parents[1]/'data'/'closed_02.json'
    return json.loads(file.read_text())
def extract0(fields):
    return rb.extract([fields.g[j,1,1] for j in range(3)])
def test():
    c=loadclosed()
    t=sy.Symbol('t')
    closed=[sy.S.Zero]*3
    for j,(rational,log) in enumerate(c):
        # The exterior expansion at t=ia/r has removable apparent poles at t=0.
        a,b=[sy.sympify(s0,locals={'x':t}) for s0 in [rational,log]]
        atanh=sum(t**k/k for k in range(1,17,2))
        g=sy.cancel(a+b*atanh)
        assert sy.denom(g).subs(t,0)!=0
        f=sy.series(g,t,0,3).removeO().expand()
        for i in range(3):closed[i]+=x**(2-j-i)*f.coeff(t,i)
    s=getmetric();actual=extract0(s);shift=change((0,2))
    error=[sy.factor(v-w-sy.Rational(4,3)*z) for v,w,z in zip(actual,shift,closed)]
    assert error==[-sy.Rational(16,21),-sy.Rational(544,105),sy.Rational(8116,6615)]
    print('closed ORG modes',closed,'unused regular constants',error)
    k=(2,1,1)
    orig=F.diff
    def diff(self,j,m):
        if j!=1:return orig(self,j,m)
        return orig(self,j,m)+F((1-P)*self.p.derivative(4),self.a,self.b,self.c-1)
    F.diff=diff
    try:
        assert not s.residual(k,addmat(s.g[k],scaleg(decayer(),Q(64))))
        fi=s.g[k]
    finally:F.diff=orig

    def aspoly(v):
        ll=sum((F(Q(2**j,j),-j) for j in range(1,16)),nil)
        terms=nil
        for (n,b,k,p,u,t),w in v.p.terms():
            assert not t
            mon=F(w*Z**b*W**k*P**p,v.a+n,v.b,v.c)
            for j in range(u):mon*=F(W)-ll
            terms+=mon
        return terms
    h=[[aspoly(v) for v in row] for row in fi]
    shifted=rb.extract([s.g[j,1,1] for j in (0,1)]+[h])
    diff=sy.factor(shifted[2]-actual[2])
    assert coeff(diff)==-16,coeff(diff)
    print('unit C shifts projected master by',coeff(diff),'at r^-5')
if __name__=='__main__':test()
