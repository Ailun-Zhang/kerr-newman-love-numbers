"""Column calibration and exact field conversion in the physical mass frame."""
from em import *
import em
import chart as ch
from kerr_waves import phase

def inp(filename,k):
    a=json.loads((dir0/filename).read_bytes())[k]
    def get(t):
        b,co=a[t]
        return F(ctx.from_dict({(n,y,j,m0):R(v) for n,y,j,m0,v in co if n<=D and j<=NS}),b)
    return sym(lambda i,j:get(i*4+j)),[get(x)for x in (16,17,18,19)]

def cols(f,d,m):return ch.harmonic0(ch.shx(f,d),m)

def k(f,d,l):return ch.pick(f.get(l,zero),d-l)

def expand(f):
    return mg(f[0],ch.expand_special),[ch.expand_special(v)for v in f[1]]

def bare(h):
    return ch.strip(h-ch.logd(h)*F(Q))

def data(q):return [[int(k),int(t),str(r)]for(n,y,k,t),r in q.p.terms()]

def ext():
    return (eu.load('Z'),[zero]*4)

@lru_cache(None)
def metric(l,m):
    # The earlier model installs an ingoing background globally. Construct fresh
    # Hertz modes in their own BL chart first and verify again in regular coordinates.
    if m==2 and l<=6:return incoming[l]
    saved=(g0.g,g0.gi,g0.bg)
    try:
        g0.g=mm(mm(transpose(S0(1)),bk),S0(1))
        g0.gi=mm(mm(T,ik),transpose(T))
        g0.bg=g0.field0()
        v=ing(mode(l,m,magnetic=bool((l-m)%2)),m)
    finally:g0.g,g0.gi,g0.bg=saved
    assert no(eq(v,l,m))
    return v

@lru_cache(None)
def col(l,m):
    h=metric(l,m)
    assert no(eq(h,l,m))
    return ch.observe({1:h[0]},{0:0,1:l},{0:0,1:m})[0][1]
