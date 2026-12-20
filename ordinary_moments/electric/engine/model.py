"""Kerr background and ingoing homogeneous metric waves, b=1 and u=ia."""
from pathlib import Path
import sys,os,time
os.environ['USE_Q']='0';os.environ.pop('USE_U',None)
os.environ['KN_RADIAL_DEPTH']=os.getenv('DK','24')
sys.dont_write_bytecode=True
here=Path(__file__).resolve().parent
import geom as g0
import flint as fl
start=time.monotonic()
NS=int(os.getenv('NS','2'))
UC=g0.U**(NS+1)
def trim(p):
    if not p:return p
    a=p.degrees()
    if a[0]>g0.D:p=p%g0.M
    if a[2]>NS:p=p%UC
    return p
g0.trim=trim
F=g0.F
def trv(x):return F(trim(x.p),x.b)
for v in ('si','delinv','w','a','delta','sig','h'):setattr(g0,v,trv(getattr(g0,v)))
g0.g=[[trv(v) for v in row] for row in g0.g]
g0.gi=[[trv(v) for v in row] for row in g0.gi]
g0.bg=g0.field0()
from geom import F,z,c,s,u,unit,zero,ctx,sym,mat,mm,eq,addm,scale,empty,plus,calc,extend,I,D,Z,U,Y,Q
from kerr_waves import phase,incident,mode
from kerr_metric import signed_shape
from sources import no
from functools import lru_cache
R=fl.fmpq
def fp(*args):
    print(f"{time.monotonic()-start:.2f}",*args,flush=True)
def mg(a,f):
    return sym(lambda i,j:f(a[i][j]))
def map0(h,f):return mg(h[0],f),[zero]*4
def ord0(v,axis,j):
    d={}
    for inds,x in v.p.terms():
        if inds[axis]!=j:continue
        k=list(inds);k[axis]=0;d[tuple(k)]=x
    return F(ctx.from_dict(d),v.b).norm()
def ow(h,j):return map0(h,lambda v:ord0(v,2,j))
def blank(h):return [v for row in h[0] for v in row if v]
def dep(h):return max([v.p.degrees()[0] for v in blank(h)]+[-1])
def deg(h):
    return [dep(ow(h,j)) for j in range(NS+1)]
def transpose(h):return mat(lambda i,j:h[j][i])
def ident(i,j):return unit if i==j else zero
h,delta,a=g0.h,g0.delta,g0.a
S0=lambda k:mat(lambda i,j:ident(i,j)+(k*(h if i==0 else a if i==3 else zero)/delta if j==1 else zero))
T=S0(-1)
bk=mm(mm(transpose(T),g0.g),T)
ik=mm(mm(S0(1),g0.gi),transpose(S0(1)))
assert all(not (mm(bk,ik)[i][j]-ident(i,j)) for i in I for j in I)
def ing(h,m):
    return scale((mm(mm(transpose(T),h[0]),T),[zero]*4),phase(-m))
incoming={l:ing(mode(l,2,magnetic=bool(l%2)),2) for l in range(2,7)}
g0.g=bk;g0.gi=ik
g0.bg=g0.field0()
