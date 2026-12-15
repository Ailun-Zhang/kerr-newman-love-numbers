"""Vacuum Ricci contraction projected on the advanced Kerr output.
Conventions +---, ingoing EF (v,r,c=cos theta, psi=-i phitilde), B=i a, M=1.
All metric amplitudes scaled by 144 to evaluate over the integers.
"""
from algebra import *
from fractions import Fraction as F
from functools import lru_cache
import json,sys,time
iv=range(4)
S=t*t; sig=r*r-B*B*c*c; isg=r**-2*geom(B*B*c*c*r**-2)
A=r*r-B*B;D=A-2*r
g=[[1-2*r*isg,-one,zero,2*B*r*S*isg],[-one,zero,zero,B*S],[zero,zero,-sig*S**-1,zero],[2*B*r*S*isg,B*S,zero,S*(A-2*B*B*r*S*isg)]]
gi=[[B*B*S*isg,-A*isg,zero,B*isg],[-A*isg,-D*isg,zero,B*isg],[zero,zero,-S*isg,zero],[B*isg,B*isg,zero,S**-1*isg]]
def mat(f):return [[f(i,j) for j in iv] for i in iv]
def ten(f):return [[[f(i,j,k) for k in iv] for j in iv] for i in iv]
def dot(a,b):return mat(lambda i,j:sum((a[i][k]*b[k][j] for k in iv),zero))
def pd(f,i,m):
    return zero if i==0 else f.dr() if i==1 else f.dc() if i==2 else -m*f
def angular(m):
    return [3*c*c-1,2*c*t,S][abs(m)]
def hmetric(m,adv=False,slot=None):
    q=B*m;x=r-1;d2=1+B*B
    if adv:
        # U=3 Delta^2 with derivatives of phase included.
        u=3*D**2;u1=6*D*(D.dr()-q);u2=u1.dr()-12*q*(D.dr()-q)
    else:
        u=3*x**4+6*q*x**3-6*(d2-q*q)*x**2-2*q*(5*d2-2*q*q)*x+3*d2**2-8*d2*q*q+2*q**4
        u1=u.dr();u2=u1.dr()
    if slot is not None: u,u1,u2=[3*one if i==slot else zero for i in range(3)]
    e=angular(m);N=[one,zero,zero,-B*S]
    h=mat(lambda i,j:zero)
    for s in (-1,1):
        b=[-s*B,zero,sig*S**-1,-s*A]
        iz=r**-1*geom(s*B*c*r**-1); iw=r**-1*geom(-s*B*c*r**-1)
        def op(f,l,sign):return -t*f.dc()+(l*c+sign*s*m)*f*t**-1
        H=op(op(e,0,-1),-1,-1)
        h1=op(H,2,1);h2=op(h1,1,1)
        assert not (h2-24*e)
        nn=-iw**2*u*(h2-2*s*B*t*iz*h1)
        bb=-iw**2*S*(u2-2*u1*iz)*H
        nb=-iw**2*t*((u1-u*iz-u*iw)*h1-s*B*t*(iz-iw)*H*u1)
        h=mat(lambda i,j:h[i][j]+nn*N[i]*N[j]+bb*b[i]*b[j]+nb*(N[i]*b[j]+b[i]*N[j]))
    mix=dot(gi,h)
    assert not sum(mix[i][i] for i in iv)

    return h
