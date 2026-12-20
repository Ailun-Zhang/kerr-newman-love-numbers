"""Ingoing Einstein-Maxwell equations for a cubic octupole, b=1 and u=ia.
The angular basis suppresses S^(m/2) and uses w=i phi in the +--- convention.
"""
from pathlib import Path
import json,sys,os,time,math
dir0=Path(__file__).resolve().parent
base=dir0/'engine'
os.environ['TURN_SPIN']=os.environ.get('KERR_SPIN','0');os.environ['TURN_DEPTH']=os.environ.get('KERR_DEPTH','34')
sys.path.insert(0,str(base))
import euler33 as eu
from model import *
from kerr_waves import H
from indicial import shape
from geom import W,der
dyn=eu.dyn
def parts0(i):return [(a,i-a)for a in range(i+1)]
g0.part=parts0
def ow0(h,n):
    return (mg(h[0],lambda x:ord0(x,2,n)),[ord0(x,2,n) for x in h[1]])
def nz(h):return [v for row in h[0]for v in row if v]+[v for v in h[1]if v]
def degree(h):return max([v.p.degrees()[0]for v in nz(h)]+[-1])
def show(x,n=170):return str(x)[:n]
@lru_cache(None)
def maxwell(l,m,eps):
    # S2; plus and minus fields, no radial logarithms.
    y=H(l,m);B=(s*g0.der(y,0,2,m)-eps*m*y).norm()
    lam=l*(l+1);e=l+1
    v=unit;h0=unit;t0=zero
    for n in range(1,e+1):
        k=e-n
        h1=((k+2)*(k+1)*u*u*t0+2*(k+1)*(k-u*m)*h0)/((k-l-1)*(k+l))
        v+=h1*z**n
        h0,t0=h1,h0
    d=v.dr(e)
    assert not delta*d.dr(e-1)+2*u*m*z*d-lam*v
    t=eps*u*z
    av=(-(lam*y*v+t*B*d)/(2*lam)/(1-t*c)).norm()
    ay=(-B*((1+t*c)*d-v)/(2*lam*s)).norm()
    aw=(u*z*s*av-eps*s*ay).norm()
    fld=(empty()[0],[av,zero,ay,aw])
    rr=eq(fld,l,m)
    assert no(rr),(l,m,eps,show(nz(rr)))
    return fld
def el(l,m,odd=False):return plus(maxwell(l,m,1),scale(maxwell(l,m,-1),(-1 if odd else 1)))
def external():
    fld=plus(plus(el(3,1),scale(el(2,1,True),-8*u*z/15)),scale(el(1,1),8*u**2*z**2/25))
    assert no(eq(fld,3,1))
    return fld
def sph0(v):
    ret=dyn_saved(v)
    for i,p in enumerate(v[1]):
        yv=p.norm()
        if not yv:continue
        assert yv.b>=-4
        for(k,j,a,t),w in (yv.p*g0.sp(yv.b+4)).terms():ret[(16+i,int(j),int(k),int(a),int(t))]=w
    return ret
dyn_saved=dyn.sph
dyn.sph=sph0
def solve(q,num,verbose=False):
    d=3*num;m=num
    h=empty();extend(q,num,*h,d,m)
    src=calc(q,num,d,m)
    dyn.template=lambda l:make(l,num)
    dyn.angular_engine.cache_clear();top=d+NS
    fp('initial',num,degree(src),len(nz(src)))
    for j in range(NS+1):
        rhs=ow0(plus(src,eq(h,d,m)),j)
        if no(rhs):continue
        force=dyn.forcing(rhs,top)
        for l,t in force.items():
            if not t:continue
            fp('target',j,l,max(k for i,k,t0 in t),set(t0 for i,k,t0 in t))
            opts=[((0,14+j,0),)] if num==2 else [((0,16+j,0),(1,16+j,0))]
            if num==3 and j>=1:opts+=[((0,18,1),(1,16,4),(3,11,4))]
            if num==3 and j>=2:opts+=[((0,20,3),(1,17,4),(3,15,4),(5,10,0))]
            if num==3 and j>=3:opts+=[((0,22,3),(1,19,5),(3,17,4),(5,15,3),(6,12,0))]
            if num==3 and j>=4:opts+=[((0,24,4),(1,21,5),(3,19,5),(5,17,4),(6,15,3),(7,11,0))]
            for opt in opts:
                try:p=dyn.solve_l(l,d,top,t,(opt,),verbose);break
                except ArithmeticError:
                    if opt==opts[-1]:raise
            h=plus(h,scale(p,u**j))
            fp('solved',l,j,degree(p))
        rr=ow0(plus(src,eq(h,d,m)),j)
        assert no(rr),(num,j,show(nz(rr)))
    extend(q,num,*h,d,m)
    assert no(calc(q,num,d,m))
    return h
def entry(x):return [int(x.b),[[int(i),int(y),int(k),int(t),str(w)]for(i,y,k,t),w in x.p.terms()]]
def export(h):return [entry(x)for row in h[0] for x in row]+[entry(x)for x in h[1]]
