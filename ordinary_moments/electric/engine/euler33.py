"""Regular radial basis and differentiation at fixed spin truncation."""
from pathlib import Path
import sys,os,time,json
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
sys.dont_write_bytecode=True
root=Path(__file__).resolve().parent
case=root
os.environ.update(NS=os.environ.get('TURN_SPIN','2'),DK=os.environ.get('TURN_DEPTH','35'))
import dynamic as dyn
from model import *
from geom import W
from dynamic import sph
@lru_cache(None)
def dr_word(t):
    # 0:1,1:L,2:L²,3:Li2,4:L³,5:Li3,6:Li4,7:Li5.
    return {1:(0,1,0),2:(1,2,0),3:(1,1,1),4:(2,3,0),
            5:(3,1,1),6:(5,1,1),7:(6,1,1)}[t]
def Dfun(x,d):
    if not x or x.p.degrees()[3]==0:return x.dr(d)
    vals=[{},{}]
    for (n,y,j,t),b in x.p.terms():
        if not t:continue
        w,coeff,k=dr_word(int(t));ky=(n,y,j,w)
        vals[k][ky]=vals[k].get(ky,0)+coeff*b
    return x.dr(d)+F(ctx.from_dict(vals[0]),x.b)+dyn.gZ*F(ctx.from_dict(vals[1]),x.b)
@lru_cache(None)
def ak(t,j):
    if j==0:return int(t==0)
    if t in [1,3,5]:return R(1,j**((t+1)//2))
    if t==2:return sum((ak(1,i)*ak(1,j-i)for i in range(j+1)),R(0))
    if t==4:return sum((ak(2,i)*ak(1,j-i)for i in range(j+1)),R(0))
    if t>=6:return R(1,j**(t-2))
    return 0
@lru_cache(None)
def basis(d,terms):
    out=[]
    def push(f):
        g=Dfun(f,d);h=Dfun(g,d)
        out.append((f,[[(int(k),int(t),v)for(k,y,u,t),v in x.p.terms()]for x in [f,g,h]]))
    for t,N,pole in terms:
        for k in range(N+1):push(F(Q**t*Z**k))
        if not pole:continue
        C0=1-2*z;inv=1/C0;a0=F(Q**t)
        for n in range(1,pole+1):
            a0-=C0**(n-1)*ak(t,n-1)
            push(a0*inv**n)
    return out
dyn.basis=basis
def parts(i):return [(a,i^a)for a in range(i+1)if a&i==a]
g0.part=parts
orig_der=g0.der
def deriv(x,d,i,m,log=False):
    if i==1 and not log:return Dfun(x,d)
    return orig_der(x,d,i,m,log)
g0.der=deriv
@lru_cache(None)
def load(name):
    table=json.loads((case/(name+'.json')).read_bytes())
    def entry(i,j):
        terms,(sp,sg,dg)=table[i*4+j]
        assert not dg and sg<=0
        p=ctx.from_dict({(n,y,k,0):R(q)for n,y,k,t,q in terms if n<=D and k<=NS})
        return (F(p,sp)/g0.sig**(-sg)).norm()
    return sym(entry)
