"""Finite, log and nuisance checks of a scalar ring observable in exact arithmetic."""
from ring_tests import *
y=sy.Symbol('y')
D5=sy.Rational(16,135)
def summary(kw):
    vals=ring_values(getmetric(**kw))
    A,B,C=[row[0] for row in vals]
    u,v=response(vals)
    f=(1-2/x)
    assert sy.factor(A+2*f)==0
    # Half variation of calibrated probe intensity, relative to the fixed spinless value.
    # |A+B ia-C a^2|^2/4 = f^2+a^2(B^2-2AC)/4
    W=sy.factor((B**2-2*A*C)/4)
    scaled=sy.factor(v*f**2)
    spinless=sy.factor(u*f**2)
    intensity=sy.factor(scaled+W*u)
    return {label: sy.expand(val) for label,val in [
        ('unweighted',coeff(v)),('spin0',coeff(spinless)),('weighted',coeff(scaled)),
        ('intensity',coeff(intensity)),('ell4',far(v).coeff(y,-2)),('sm2',far(v).coeff(y,2))]}

