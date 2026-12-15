"""Direct helical perturbation, independent of the axis-anchor solutions.
p=i Omega = i omega/2, B=i a. Keep exactly O(B p g2).
The axial anchor is a pure coordinate rotation of exact Kerr in ingoing time.
"""
import ring_field as rf
from ring_field import *
from ring_tests import coeff
def compute(xtra=None,verbose=False):
    s=Series(2,2,0,2)
    assert not s.residual((1,0,0),kerr1())
    for i in range(2):
        g0=s.g[i,0,0]
        k=(i,1,0)
        delta=[[g0[3][l]*int(j==0)+g0[3][j]*int(l==0) for l in ii] for j in ii]
        assert not s.residual(k,delta)
        s.step((i,0,1),lomin=-6,logmax=2)
    s.step((0,1,1),lomin=-6,logmax=2,external=xtra or {})
    top=(1,1,1)
    out=finalstep(s,top,show=verbose)
    assert not s.residual(top,rb.metric(out,2))
    prev=rf.grades
    rf.grades=[k for k in prev if k[0]<2]
    try:X,L=projected(s)
    finally:rf.grades=prev
    assert not any(L[i,1,0] or X[i,1,0] for i in range(2))
    a,b,c,d=[expr(X[k]) for k in [(0,0,1),(1,0,1),(0,1,1),(1,1,1)]]
    out=sy.factor((b*c-a*d)/8)
    return out
def run():
    for xtra in [None,{2:1},{3:1},{4:1}]:
        with contextlib.redirect_stdout(io.StringIO()):v=compute(xtra)
        if not xtra:print('whole',v,'asymptotic',far(v))
        print('extras',xtra,'coefficient',coeff(v),flush=True)
        assert sy.expand(coeff(v)+sy.Rational(752,225)+sy.Rational(64,15)*h)==0
if __name__=='__main__':run()
