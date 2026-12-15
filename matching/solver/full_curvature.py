"""Independent four-dimensional curvature calculation on rational equatorial points.
Input is the metric alone from ring_field.getmetric(), optionally gauge transformed.
All derivatives use local Taylor algebra, then a full 6x6 bivector contraction.
No precomputed inverse, connection or Riemann tensor is used.
"""
import itertools
from ring_field import getmetric,ring_values,grades,F,Q,W,Z,ii,mat,addmat,nil,sy,x,h,pd
import flint
flint.ctx.threads=1
ctx=flint.fmpq_mpoly_ctx.get(('B','anchor','probe','dr','c'))
B,a,b,dr,c=ctx.gens()
one=ctx.constant(1);zero=one*0
mods=(B**3,a*a,b*b,dr**3,c)
def proj(v):
    if not v:return zero
    deg=v.degrees()
    for i,n in enumerate([2,1,1,2,0]):
        if deg[i]>n:v=v%mods[i]
    return v
def mul(*args):
    v=args[0]
    for w in args[1:]:v=proj(v*w)
    return v
def power(u,q):
    """scalar jet to power q. For sqrt, use the known positive background square root."""
    if q==0:return one
    k=u[(0,0,0,0,0)]
    base=k**q if isinstance(q,int) else Q(round(float(k)**(-0.5)))**-1
    if not isinstance(q,int):assert base*base==k
    z=u/k-one;w=one;out=one
    for i in range(1,7):
        w=mul(w,z)*((q-i+1)/Q(i));out+=w
    assert not mul(w,z)
    return out*base
def lie(g,X,m,n):
    return [[sum((X[k]*g[i][j].diff(k,n)+g[k][j]*X[k].diff(i,m)+g[i][k]*X[k].diff(j,m) for k in ii),nil).simple() for j in ii] for i in ii]
def shift(g,kind):
    """Diffeomorphisms include a first-order logarithmic re-identification and a mixed one."""
    out=dict(g)
    if not kind:return out
    for i in range(3):
        if kind==1:
            v=F(W,-1)
            X=[nil,v,nil,nil]
            out[i,1,1]=addmat(out[i,1,1],lie(g[i,0,0],X,2,0))
        if kind==2:
            X=[F(3*W,1),F(4*W,2),F(Z*W,0,1),nil]
            for j in range(2):
                out[i,1,j]=addmat(out[i,1,j],lie(g[i,0,j],X,0,2*j))
                if i:
                    Y=[nil,nil,nil,F(7*W)]
                    out[i,1,j]=addmat(out[i,1,j],lie(g[i-1,0,j],Y,0,2*j))
    return out
def seriespow(r,n):
    t=one;out=one
    for i in range(1,5):
        t=t*dr*(n+1-i)/(Q(i)*r)
        out+=t
    return out*(Q(r)**n)
def make_eval(R,H,P):
    d=R-2
    log=H*one+sum((-1)**(k+1)*dr**k/(k*R**k) for k in range(1,5))
    li=P*one;prod=log*seriespow(d,-1)
    for j in range(4):li-=prod[(0,0,0,j,0)]*dr**(j+1)/(j+1)
    def mon(y,m):
        if not y:return zero
        z=1-(y.b+m)*c**2
        f=zero
        for (rn,cn,ln,pn,tn,nn),v in y.p.terms():
            assert not tn and not nn
            if cn>2:continue
            tt=(ln,pn,cn,rn+y.a,y.c)
            if tt not in cache:
                cache[tt]=((log**ln*li**pn)*c**cn*seriespow(R,rn+y.a)*seriespow(d,y.c))%(dr**5)
            f+=v*cache[tt]
        return ((f*z)%(c**3))%(dr**5)
    cache={}
    return mon
def d(z,i):
    return zero if i==0 else z.derivative(3) if i==1 else z.derivative(4) if i==2 else 2*b*z.derivative(2)
def mtx(fn):return [[fn(i,j) for j in ii] for i in ii]
def mm(A,C):return mtx(lambda i,j:sum(mul(A[i][k],C[k][j]) for k in ii))
def inv(A,R):
    inv0=[[zero,one,zero,zero],[one,one*(1-Q(2,R)),zero,zero],[zero,zero,one/(R**2),zero],[zero,zero,zero,-one/(R**2)]]
    X=mm(inv0,A)
    X=mtx(lambda i,j:one*int(i==j)-X[i][j])
    v=inv0
    for k in range(6):
        u=mm(X,v);v=mtx(lambda i,j:inv0[i][j]+u[i][j])
    assert mm(v,A)==mtx(lambda i,j:one*int(i==j))
    return v
def solve(g,R,H,P):
    calc=make_eval(R,H,P)
    G=mtx(lambda i,j:sum(B**l*a**u*b**v*calc(g[l,u,v][i][j],v) for l,u,v in grades))
    G0=mtx(lambda i,j:proj(G[i][j]))
    gi=inv(G0,R)
    U={(k,i,j):proj((d(G[k][j],i)+d(G[k][i],j)-d(G[i][j],k))/2) for k,i,j in itertools.product(ii,repeat=3)}
    V={(k,i,j):sum(mul(gi[k][n],U[n,i,j]) for n in ii) for k,i,j in itertools.product(ii,repeat=3)}
    def dd(i,j,k,l):return proj(d(d(G[i][j],k),l))
    def A(i,j,k,l):
        return (dd(i,l,j,k)+dd(j,k,i,l)-dd(i,k,j,l)-dd(j,l,i,k))/2+sum((mul(U[n,j,k],V[n,i,l])-mul(U[n,j,l],V[n,i,k]) for n in ii),zero)
    pairs=list(itertools.combinations(ii,2))
    C={(i,j,k,l):A(i,j,k,l) for i,j in pairs for k,l in pairs}
    def Rm(i,j,k,l):
        if i==j or k==l:return zero
        return (-1 if i>j else 1)*(-1 if k>l else 1)*C[tuple(sorted((i,j))+sorted((k,l)))]
    for i,j in itertools.product(ii,repeat=2):
        err=sum(mul(gi[k][l],Rm(i,k,j,l)) for k,l in itertools.product(ii,repeat=2))
        assert not err,(i,j,err)
    g2={(i,j,k,l):mul(gi[i][k],gi[j][l])-mul(gi[i][l],gi[j][k]) for i,j in pairs for k,l in pairs}
    mat={(i,j,k,l):sum(mul(g2[i,j,u,v],C[u,v,k,l]) for u,v in pairs) for i,j in pairs for k,l in pairs}
    L=power(sum(mul(mat[i,j,k,l],mat[k,l,i,j]) for i,j in pairs for k,l in pairs)/12,Q(1,2))
    grad=[d(L,i) for i in ii]
    up=[sum(mul(gi[i][k],grad[k]) for k in ii) for i in ii]
    norm=sum(mul(up[i],grad[i]) for i in ii)
    X=-2*(L+mul(gi[2][2],power(norm,-1),sum(mul(up[i],up[j],Rm(i,2,j,2)) for i,j in itertools.product(ii,repeat=2))))
    X=X%(dr**2)
    assert not (X%a)%b
    xp=(X.derivative(1)%a)%b
    xq=(X.derivative(2)%a)%b
    xpq=(X.derivative(1).derivative(2)%a)%b
    lp=(L.derivative(1)%a)%b;lq=(L.derivative(2)%a)%b
    anchor=(xpq+mul(lp,xq.derivative(3))*Q(R**4,3)+mul(lq,xp.derivative(3))*Q(R**4,3))%dr
    T=xq%dr
    def split(t):return tuple(t[(i,0,0,0,0)] for i in range(3))
    t=split(T);d0=split(anchor)
    yy=-Q(3,8)*(t[1]*d0[1]-t[0]*d0[2]-t[2]*d0[0])
    return t,d0,yy
def run():
    for alpha in [Q(4,3),0]:
        s=getmetric(alpha=alpha);res=ring_values(s)
        for R,H,P in [(3,Q(2,7),Q(-3,5)),(5,Q(9,11),Q(1,15)),(16,Q(1,3),Q(-13,16))]:
            init=None
            for kind in (0,1,2):
                out=solve(shift(s.g,kind),R,H,P)
                if not kind:
                    def evaluate(k):return tuple(Q(str(row[k].subs({x:R,h:sy.Rational(str(H)),pd:sy.Rational(str(P))}))) for row in res)
                    assert out[:2]==(evaluate(0),evaluate(1)),(out,evaluate(0),evaluate(1))
                    init=out
                if kind==1:assert out==init
                if kind==2:assert out[0]==init[0] and out[2]==init[2]
                print('PASS',alpha,R,H,P,kind,out[2],flush=True)
if __name__=='__main__':run()
