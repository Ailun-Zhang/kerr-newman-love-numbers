"""Independent stationary Ernst and additive angular pullback.
Gamma from reduced stationary 3-geometry, twist from curl of O_i=g_vi/f,
and polynomial first-order inversion of angular equations, no Lie series.
"""
from pathlib import Path
import os,sys,json,math,itertools
from euler33 import *
from kerr_waves import phase
W0=g0.W
dirn=(1,2,3)
angs=(2,3)
R=fl.fmpq
def clean(x):
    v=x.norm()
    if not v:return zero
    assert v.b>=0, repr(v)[:100]
    return F(v.p*g0.sp(v.b))
def pick(h,k):return ord0(h,0,k)
def logd(h):return ord0(h,3,1)
def deriv(x,d,i,m):
    if i==1:return x.dr(d)+logd(x)
    return orig_der(x,d,i,m)
def strip(v):return F(trim(v.p),v.b).norm()
zh=lambda k:F(Z**k)
def shx(v,d):
    # r=x+1; ring uses z=1/x after this call. q=1 ln r -> ln x+ln(1+1/x).
    a=clean(v)
    p={}
    for (n,y,k,t),q in a.p.terms():
        w=q
        for j in range(D+1-n):
            if not w:break
            key=n+j,y,k,t
            p[key]=p.get(key,0)+w
            w=w*R(d-n-j,j+1)
    h=F(ctx.from_dict(p))
    return strip(h+logd(h)*sum((zh(i)*R((-1)**(i+1),i)for i in range(1,D+1)),zero))
@lru_cache(None)
def special(t):
    Lr=F(Q)-F(Q**2)
    if t==0:return unit
    if t==1:return Lr
    if t==3:
        return F(Q**3)-sum((zh(n)*2**n*(Lr+R(1,n))/n for n in range(1,D+1)),zero)
    if t>=5:
        source=2*z/(1-2*z)*special(3 if t==5 else t-1)
        return F(Q**(t-1))-sum((zh(n)*(pick(source,n)+logd(pick(source,n))/n)/n for n in range(1,D+1)),zero)
    raise ValueError(t)
def expand_special(v):
    terms={}
    for (n,y,k,t),q in v.p.terms():
        if n>D or k>NS:continue
        terms.setdefault(t,{})[n,y,k,0]=q
    return strip(sum((F(ctx.from_dict(q),v.b)*special(t)for t,q in terms.items()),zero))
def prod2(a,b):
    return {j:sum((a[k]*b[l]for k,l in parts(j)),zero).norm()for j in a}
def reciprocal(a):
    t={0:1/a[0]}
    for j in sorted(a):
        if not j:continue
        t[j]=(-t[0]*sum((a[b]*t[c0]for b,c0 in parts(j)if b),zero)).norm()
    assert all(not (v-int(j==0)) for j,v in prod2(a,t).items())
    return t
def times(a,b):return {k:(a[k]+b[k]).norm()for k in a}
def matkeys():return [(i,j)for i in dirn for j in dirn if i<=j]
def at(g,i,j):return g[min(i,j),max(i,j)]
def raw3(fields,d,m):
    # Transform covariant fields to a common BL angle at fixed v. Skip the
    # exact time-gradient dr_* in O_r, which drops out of its exterior curl.
    if not fields:raise ValueError
    td={0:bk,**fields};tags=sorted(td)
    shift=u*z/(1-2*z-u*u*z*z)
    f={j:(td[j][0][0]*phase(m[j])).norm()for j in tags}
    ti={}
    for i in dirn:
        ti[i]={j:((td[j][0][i]+(td[j][0][3]*shift if i==1 else zero))*phase(m[j])).norm()for j in tags}
    def spatial(i,k,t):
        h=t[i][k]
        if i==1:h+=t[3][k]*shift
        if k==1:h+=t[i][3]*shift
        if i==k==1:h+=t[3][3]*shift*shift
        return h.norm()
    G={}
    for i,k in matkeys():
        bare={j:(phase(m[j])*spatial(i,k,td[j])).norm()for j in tags}
        Gi=prod2(ti[i],ti[k]);H=prod2(f,bare)
        G[i,k]={j:(Gi[j]-H[j]).norm()for j in tags}
    gamma={j:{ik:g[j]for ik,g in G.items()}for j in tags}
    invf=reciprocal(f)
    O={i:prod2(invf,ti[i])for i in dirn}
    # gamma has det = -g f^2 in the w=i phi spatial coordinates.
    g11=G[1,1];g22=G[2,2];g33=G[3,3];g12=G[1,2];g13=G[1,3];g23=G[2,3]
    def abc(a,b,c):return prod2(a,prod2(b,c))
    detlists=[abc(*v)for v in ((g11,g22,g33),(g12,g13,g23),(g11,g23,g23),(g22,g13,g13),(g33,g12,g12))]
    negdet={j:sum((w[j]*p for w,p in zip(detlists,[-1,-2,1,1,1])),zero).norm()for j in tags}
    root0=1-2*z-u*u*z*z*c*c
    assert not negdet[0]-root0**2
    vol={0:root0}
    for j in tags[1:]:
        vol[j]=((negdet[j]-sum((vol[b]*vol[a]for a,b in parts(j)if a and b),zero))/(2*root0)).norm()
    norm=prod2(prod2(f,f),reciprocal(vol))
    curl={}
    for i,k,p in [(1,2,3),(2,3,1),(3,1,2)]:
        curl[i]={j:(deriv(O[p][j],d[j]+W0[p],k,m[j])-deriv(O[k][j],d[j]+W0[k],p,m[j])).norm()for j in tags}
    twist={}
    for i in dirn:
        q=[prod2(at(G,i,p),curl[p])for p in dirn]
        twist[i]=prod2(norm,{j:-sum((row[j]for row in q),zero)for j in tags})
    tau={}
    for j in tags:
        if m[j]:
            tau[j]=(twist[3][j]/m[j]).norm()
        else:
            t=clean(twist[2][j])
            tau[j]=F(ctx.from_dict({(n,y+1,k,q):w/(y+1)for (n,y,k,q),w in t.p.terms()}))
        for i in dirn:
            er=deriv(tau[j],d[j],i,m[j])-twist[i][j]
            assert not er,('twist',j,i,str(er)[:120])
    den=times(f,tau);den[0]+=1
    h=reciprocal(den)
    xi={j:(2*h[j]-int(j==0)).norm()for j in tags}
    assert not xi[0]-z/(1-z+u*z*c)
    assert not at(gamma[0],2,2)-root0/s
    assert not at(gamma[0],3,3)+(1-2*z-u*u*z*z)*s
    return gamma,xi
def coord_increment(h,d,m,V):
    # One field scalar component, only the ordinary Taylor terms in V,
    # no derivatives on V. Additive coordinate map X=x+V.
    return sum((V[i]*deriv(h,d,i,m)for i in dirn),zero).norm()
def liebase(g,V,d,m):
    def comp(i,j):
        h=coord_increment(g[i,j],W0[i]+W0[j],0,V)
        for a0 in dirn:
            h+=at(g,a0,j)*deriv(V[a0],d+1-W0[a0],i,m)
            h+=at(g,i,a0)*deriv(V[a0],d+1-W0[a0],j,m)
        return h.norm()
    return {ij:comp(*ij)for ij in matkeys()}
def plus3(g,h):return {k:(g[k]+h[k]).norm()for k in g}
def direct(g,x,d,m,V,j):
    # Exact coefficient of tag j under the additive coordinate map.
    @lru_cache(None)
    def family(t):
        if not t:return [()]
        return [(k,)+rest for k,b in parts(t)if k&(t&-t) and k in V for rest in family(b)]
    @lru_cache(None)
    def jac(t,a,i):
        if not t:return F(int(a==i))
        if t not in V:return zero
        return deriv(V[t][a],d[t]+1-W0[a],i,m[t]).norm()
    @lru_cache(None)
    def tay(a,b,t):
        val=zero
        for orig,rest in parts(t):
            h=x[orig]if not a else at(g[orig],a,b)
            if not h:continue
            for partition in family(rest):
                wt=d[orig]+W0[a]+W0[b]
                def rec(f,power,left):
                    if not left:return f
                    v=V[left[0]]
                    return sum((v[k]*rec(deriv(f,power,k,m[orig]),power+W0[k]-1,left[1:])for k in dirn if v[k]),zero).norm()
                val+=rec(h,wt,partition)
        return val.norm()
    def component(i,p):
        val=zero
        for k,r in parts(j):
            for l,t in parts(r):
                for a in dirn:
                    a0=jac(k,a,i)
                    if not a0:continue
                    for b in dirn:
                        b0=jac(l,b,p)
                        if b0:val+=a0*b0*tay(a,b,t)
        return val.norm()
    return {ij:component(*ij)for ij in matkeys()},tay(0,0,j)
def avg(v):
    v=clean(v)
    q={}
    for (n,y,k,t),w in v.p.terms():
        a=n,0,k,t
        if not y%2:q[a]=q.get(a,0)+R(2,y+1)*w
    return F(ctx.from_dict(q))
def proj(v,m):return avg(v*s**m)/avg(s**m)
def harmonic0(v,m):
    # Scalar monic harmonics with full S^(m/2) removed.
    v=clean(v);coef={}
    while v:
        h=int(v.p.degrees()[1])
        amp=ord0(v,1,h)
        coef[m+h]=amp
        # independent recurrence for leading-monic Gegenbauer.
        q=R(1);poly=F(Y**h)
        for n in range(h-2,-1,-2):
            q*=-R((n+1)*(n+2),(h-n)*(h+n+2*m+1))
            poly+=F(Y**n)*q
        v=clean(v-amp*poly)
    return coef
def reflect_y(x):
    return F(ctx.from_dict({p:(-1)**p[1]*q for p,q in x.p.terms()}),x.b)
def inverse_plus(v,m):
    # Solve (1-y²)h'+[(2-m)y-m]h=v. At m=1 set h1=0 temporarily.
    v=clean(v)
    val=zero
    if not v:return val
    for n in range(int(v.p.degrees()[1])-1,-1,-1):
        if 2-m-n==0:continue
        w=ord0(v,1,n+1)/(2-m-n)
        val+=w*F(Y**n)
        v-=w*(F(Y**(n+1))*(2-m-n)-m*F(Y**n)+(n*F(Y**(n-1))if n else zero))
    if m in [1,2]:
        w=-ord0(v,1,0)/m
        val+=w;v-=w*((2-m)*c-m)
    assert not v,('polynomial obstruction',m,str(v)[:110])
    return val.norm()
def flatstep(h,m):
    A=(h[2,2]*s+h[3,3]/s)/2
    B=h[2,3]
    hp=inverse_plus(s*(A-B),m)
    hm=-reflect_y(hp)
    b=(hp+hm)/2
    c0=(hp-hm)/(2*s)
    a0=-h[3,3]/(2*s)-m*c0+c*b/s
    return [zero,clean(a0),b.norm(),c0.norm()]
def overlap(g):return avg(g[1,3]-c*s*g[1,2])*R(3,8)
def mirror(x,p):
    return F(ctx.from_dict({q:(-1)**(q[2]+p)*v for q,v in x.p.terms()}),x.b).norm()
def solve(base,orig,h,x,d,m,disp_shift=0):
    if m<0:
        assert m==-1
        positive_shift=mirror(disp_shift,0)if isinstance(disp_shift,F)else disp_shift
        v,controls=solve(base,orig,{ij:mirror(h[ij],ij.count(3))/s for ij in h},reflect_y(mirror(x,0))/s,d,1,positive_shift)
        vv=[mirror(q,int(k==3))*s for k,q in enumerate(v)]
        final=plus3(h,liebase(base,vv,d,m))
        assert not any(final[ij] for ij in [(2,2),(2,3),(3,3)])
        test=proj(shx((x+coord_increment(orig,0,0,vv))/s,d),1)
        assert not pick(test,d+2)-disp_shift
        return vv,controls
    v=[zero]*4
    controls={}
    flat={ij:F(int(ij[0]==ij[1]))for ij in matkeys()}
    flat[2,2]=unit/s;flat[3,3]=-s
    for n in range(D+1):
        rem=plus3(h,liebase(base,v,d,m))
        inc=flatstep({k:-pick(t,n)for k,t in rem.items()},m)
        if m==1:
            if n!=d+1:
                q=plus3({k:pick(t,n)for k,t in rem.items()},liebase(flat,inc,d-n,m))
                t=-overlap(q)/(d+1-n)
            else:
                xi=x+coord_increment(orig,0,0,v)
                xi+=zh(n)*coord_increment(orig,0,0,inc)
                t=pick(proj(shx(xi,d),1),d+2)-disp_shift
                controls['translation']=t
            inc[1]+=t;inc[2]-=t*c;inc[3]-=t/s
        v=[(b+zh(n)*a).norm()for a,b in zip(inc,v)]
    end=plus3(h,liebase(base,v,d,m))
    assert not any(end[ij] for ij in [(2,2),(2,3),(3,3)]),('sphere',m,d)
    if m==1:
        residual=overlap(end)
        assert not residual-pick(residual,d+1)*zh(d+1)
        controls['radial_constant']=pick(residual,d+1)
        q=proj(shx(x+coord_increment(orig,0,0,v),d),1)
        assert not pick(q,d+2)-disp_shift
        controls['dipole']=pick(q,d+2)
    return v,controls
def direction_correction(tangent,j):
    # Tangent vector at the old unit direction n. Use the finite coordinate
    # map n'=(n+b n_y+c n_w)/sqrt(1+b^2/S-S c^2), w=i phi.
    # The polar coordinate increment is not itself a vector at degree >=2.
    dy=zero;dw=zero
    for i,p in parts(j):
        if i not in tangent:continue
        b,w=tangent[i][2:]
        if p in tangent:
            a,t=tangent[p][2:]
            dy-=c*(a*b/s-s*t*w)/2
            dw+=c*b*t/s
        for r,q in parts(p):
            if r not in tangent or q not in tangent:continue
            a,t=tangent[r][2:];l,h=tangent[q][2:]
            dy-=b*(a*l/s-s*t*h)/2
            dw+=c*c*b*a*h/(s*s)+w*t*h/3
    return [zero,zero,dy.norm(),dw.norm()]
def observe(fields,d,m,shift=None):
    g,x=raw3(fields,d,m)
    V={};tt={};ct={};tangent={}
    for j in sorted(fields):
        if not m[j]:continue
        h,q=direct(g,x,d,m,V,j)
        extra=direction_correction(tangent,j)
        h=plus3(h,liebase(g[0],extra,d[j],m[j]))
        q+=coord_increment(x[0],0,0,extra)
        b,ct[j]=solve(g[0],x[0],h,q,d[j],m[j],(shift or {}).get(j,0))
        tangent[j]=b
        V[j]=[(a+b0).norm()for a,b0 in zip(b,extra)]
        a0=q+coord_increment(x[0],0,0,b)
        if m[j]>0:
            qq=shx(a0,d[j])
            tt[j]=harmonic0(qq,m[j])
            assert not proj(qq,m[j])-tt[j].get(m[j],zero)
    return tt,ct,V
