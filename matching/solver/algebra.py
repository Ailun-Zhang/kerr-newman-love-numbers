"""Truncated ring Z[B, r^+-1, c, t^+-1] with t^2=1-c^2, B=i*a.
Input normalizations clear all rational denominators before tensor arithmetic.
The t exponent is homogeneous modulo 2 per component and mode.
"""
from math import comb
from functools import lru_cache
ORDER=2
@lru_cache(None)
def binrows(n):
    return [(2*j,(-1)**j*comb(n,j)) for j in range(n+1)]
def scale(t,d):
    if not d or t==0:return d
    assert not t%2 and t>=0
    out={}
    for (i,j,k),v in d.items():
        for p,u in binrows(t//2):
            ix=(i,j,k+p);out[ix]=out.get(ix,0)+v*u
    return out
class P:
    __slots__=('t','d')
    def __init__(self,t=0,d=None):
        self.t=t;self.d={k:v for k,v in (d or {}).items() if v}
    def __repr__(self):
        return f't^{self.t}*{self.d}'
    def __bool__(self): return bool(self.d)
    def __neg__(self):return P(self.t,{k:-v for k,v in self.d.items()})
    def __add__(self,o):
        if not o:return self
        if not isinstance(o,P):o=const(o)
        if not self:return o
        tx=min(self.t,o.t)
        d=scale(self.t-tx,self.d).copy()
        for k,v in scale(o.t-tx,o.d).items():d[k]=d.get(k,0)+v
        return P(tx,d)
    __radd__=__add__
    def __sub__(self,o):return self+(-o)
    def __rsub__(self,o):return o+(-self)
    def __mul__(self,o):
        if not self or not o:return zero
        if not isinstance(o,P):return P(self.t,{k:o*v for k,v in self.d.items()})
        d={}
        for (i,j,k),v in self.d.items():
            for (l,m,n),u in o.d.items():
                if i+l<=ORDER:
                    ix=(i+l,j+m,k+n);d[ix]=d.get(ix,0)+v*u
        return P(self.t+o.t,d)
    __rmul__=__mul__
    def __pow__(self,n):
        if n==0:return one
        if n<0:
            assert len(self.d)==1
            (i,j,k),v=next(iter(self.d.items()))
            assert i==0 and v==1
            return P(n*self.t,{(0,j*n,k*n):1})
        if n==1:return self
        return self**(n//2)*self**(n-n//2)
    def dr(self):
        return P(self.t,{(i,j-1,k):j*v for (i,j,k),v in self.d.items() if j})
    def dc(self):
        out=P(self.t,{(i,j,k-1):k*v for (i,j,k),v in self.d.items() if k})
        return out-self.t*P(self.t-2,{(i,j,k+1):v for (i,j,k),v in self.d.items()}) if self.t else out

def const(n):return P(0,{(0,0,0):n})
zero,one=const(0),const(1)
B=P(0,{(1,0,0):1});r=P(0,{(0,1,0):1});c=P(0,{(0,0,1):1});t=P(1,{(0,0,0):1})
def geom(x):return sum(x**i for i in range(ORDER+1))
