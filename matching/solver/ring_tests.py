"""Perturb the low modes, higher growing moments and frame of the compensated solution."""
from ring_field import *
def setup_cases():
    return [
    ('default',{}),
    ('inertial',dict(alpha=0)),('half',dict(alpha=Q(2,3))),
    ('no_spin_dipole',dict(beta=0)),('no_mass',dict(mass=0)),
    ('extra_g2',dict(extra={(0,1,1):{2:1}})),
    ('extra_g4',dict(extra={(0,1,1):{4:1}})),
    ('extra_B3',dict(extra={(1,1,1):{3:1}})),
    ('extra_anchor_g4',dict(extra={(2,1,0):{4:1}})),
    ('extra_g2_a',dict(extra={(1,1,1):{2:1}})),
    ('extra_g2_aa',dict(extra={(2,1,1):{2:1}})),
    ('extra_g4_aa',dict(extra={(2,1,1):{4:1}})),
    ]
def coeff(t):
    n,d=map(sy.expand,sy.fraction(t))
    if t.has(pd):return far(t).coeff(sy.Symbol('y'),5)
    k=sy.degree(n,x)-sy.degree(d,x)
    vals={}
    for i in range(k,-6,-1):
        a=n.coeff(x,int(sy.degree(d,x)+i))
        sub=sum(d.coeff(x,int(sy.degree(d,x)+i-j))*v for j,v in vals.items())
        vals[i]=sy.cancel((a-sub)/d.coeff(x,sy.degree(d,x)))
    return vals.get(-5,0)
