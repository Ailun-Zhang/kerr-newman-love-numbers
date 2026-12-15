"""Independent circular 2+2 verification. Input only the Laurent coefficient arrays.
Works directly with two inverse 2x2 blocks and the Gaussian curvature of the base.
No four-dimensional connection code, no use of the coefficient solver.
"""
import itertools
import flint as f
f.ctx.threads=1
ctx=f.fmpq_mpoly_ctx.get(['z','y','u','q','a','b'])
Z,Y,U,Q,A,B=ctx.gens()
S=1-Y**2
def trim(v):
    if not v:return v
    d=v.degrees()
    if d[4]>1:v=v%(A*A)
    if d[5]>1:v=v%(B*B)
    if d[0]>7:v=v%(Z**8)
    return v
class J:
    """r^n (1-y^2)^b p(z=1/r,y,u=i*spin,q,A=g1*r^2,B=g2*r^2)."""
    def __init__(self,p,n=0,b=0):
        if isinstance(p,f.fmpq_mpoly):self.p=trim(p)
        else:self.p=ctx.constant(p)
        self.n=int(n);self.b=int(b)
    def __bool__(self):return bool(self.p)
    def __neg__(self):return J(-self.p,self.n,self.b)
    def __repr__(self):return f'J({self.p},r^{self.n},S^{self.b})'
    def __mul__(self,v):
        if not isinstance(v,J):return J(self.p*v,self.n,self.b)
        return J(self.p*v.p,self.n+v.n,self.b+v.b)
    __rmul__=__mul__
    def __add__(self,v):
        if not isinstance(v,J):v=J(v)
        if not v:return self
        if not self:return v
        assert self.n==v.n,(self.n,v.n)
        b=min(self.b,v.b)
        return J(self.p*S**(self.b-b)+v.p*S**(v.b-b),self.n,b).norm()
    __radd__=__add__
    def __sub__(self,v):return self+(-v)
    def __rsub__(self,v):return v+(-self)
    def __truediv__(self,v):
        if isinstance(v,J):return self*v.inv()
        return J(self.p/v,self.n,self.b)
    def norm(self,all_factors=False):
        p=self.p;b=self.b
        while p and (b<0 or all_factors):
            w,r=divmod(p,S)
            if r:break
            b+=1;p=w
        return J(p,self.n,b)
    def inv(self):
        v=self.norm(True)
        lead=((v.p%A)%B)%Z
        assert lead.is_constant() and lead,lead
        h=J(1/lead.leading_coefficient(),-v.n,-v.b)
        u=1-v*h
        ans=1+u
        for _ in range(3):
            u=u*u;ans=ans*(1+u)
        ans=ans*h
        assert not self*ans-1
        return ans
    def d(self,i):
        if i==0:
            t=self.n*self.p-Z*self.p.derivative(0)
            t+=2*A*self.p.derivative(4)+2*B*self.p.derivative(5)
            return J(t,self.n-1,self.b)
        return J(S*self.p.derivative(1)-2*self.b*Y*self.p,self.n,self.b-1).norm()
    def mixed7(self):
        v=self.norm()
        return J(ctx.from_dict({(7,int(y),int(u),int(q),1,1):val for (n,y,u,q,a,b),val in v.p.terms()
                              if int(n)==7 and a==1 and b==1}),v.n,v.b).norm()
    def legendre2(self):
        v=self.mixed7(); assert v.b>=0 or not v
        if not v:return ctx.constant(0)
        z=v.p*S**v.b*(3*Y**2-1)
        out=ctx.constant(0)
        for (n,y,u,q,a,b),val in z.terms():
            if y%2==0:out+=ctx.term(5*val/(2*(y+1)),(0,0,int(u),int(q),0,0))
        return out
def fields(obj,last=True):
    def data(j,n):
        out=J(0,n)
        for field,a,b in [('first',1,0),('second',0,1),('mixed',1,1)]:
            terms={(k,y,u,q,a,b):f.fmpq(c)for k,y,u,q,c in obj[field][j]
                    if last or not(a and b and k==7)}
            out+=J(ctx.from_dict(terms),n,-4)
        return out.norm()
    # Circular vacuum coordinates (r,y), Killing coordinates (t,i phi).
    sigma=J(1-U**2*Z**2*Y**2)
    delta=J(1-2*Z+(Q**2-U**2)*Z**2)
    radial=J(1,1);l=J(1,0,1)
    ua=J(U*Z);P=J(2*Z-Q**2*Z**2)/sigma
    h0=-sigma/delta+data(5,0)
    h1=-sigma*radial*radial/l+data(10,2)
    gtt=1-P+data(0,0)
    gtw=-P*ua*l*radial+data(3,1)
    gww=l*(1-ua*ua-P*ua*ua*l)*radial*radial+data(15,2)
    V0=-J(Q*Z)/sigma
    V1=V0*ua*l*radial
    for point in ['first','second','mixed']:
        t=obj[point]
        assert t[12]==t[3] and not any(t[j]for j in [1,2,4,6,7,8,9,11,13,14,17,18])
    return (h0,h1),[[gtt,gtw],[gtw,gww]],[V0+data(16,0),V1+data(19,1)]
I=(0,1)
def mat(fn):return [[fn(i,j)for j in I]for i in I]
def vec(fn):return [fn(i)for i in I]
def equations(H,G,V):
    ig=(G[0][0]*G[1][1]-G[0][1]*G[1][0]).inv()
    C=[[G[1][1]*ig,-G[0][1]*ig],[-G[0][1]*ig,G[0][0]*ig]]
    h=vec(lambda i:H[i].inv())
    # L_i=1/2 G^-1 d_i G. R_ij=K H_ij - nabla_j tr(L_i) - tr(L_i L_j).
    L=[mat(lambda a,b:sum(C[a][c]*G[c][b].d(i)/2 for c in I))for i in I]
    t=vec(lambda i:L[i][0][0]+L[i][1][1])
    w=vec(lambda i:sum(h[k]*H[k].d(i)/2 for k in I))
    def cg(k,i,j):
        return h[k]*(int(k==j)*H[k].d(i)+int(k==i)*H[k].d(j)-int(i==j)*H[i].d(k))/2
    K=-sum(H[1-i].d(i).d(i)-w[i]*H[1-i].d(i)for i in I)*h[0]*h[1]/2
    rb=mat(lambda i,j:int(i==j)*K*H[i]-t[i].d(j)+sum(cg(k,i,j)*t[k]for k in I)
             -sum(L[i][a][b]*L[j][b][a]for a,b in itertools.product(I,repeat=2)))
    # G^-1 R_Killing = -1/sqrt(|g|) partial_i[sqrt(|g|) H^ii L_i].
    def div(x):
        return sum((h[i]*x[i]).d(i)+(w[i]+t[i])*h[i]*x[i]for i in I)
    rm=mat(lambda a,b:-div(vec(lambda i:L[i][a][b])))
    rf=mat(lambda a,b:sum(G[a][c]*rm[c][b]for c in I))
    # Einstein-Maxwell product and current.
    grad=mat(lambda i,a:V[a].d(i))
    raised=mat(lambda i,a:sum(C[a][b]*grad[i][b]for b in I))
    density=sum(h[i]*grad[i][a]*raised[i][a]for i,a in itertools.product(I,repeat=2))
    eb=mat(lambda i,j:rb[i][j]+2*sum(grad[i][a]*raised[j][a]for a in I)
                              -int(i==j)*H[i]*density)
    eg=mat(lambda a,b:rf[a][b]+2*sum(h[i]*grad[i][a]*grad[i][b]for i in I)
                              -G[a][b]*density)
    em=vec(lambda a:div(vec(lambda i:raised[i][a])))
    return (eb,eg,em)
def inspect(tag,source):
    for final in [False,True]:
        eb,eg,em=equations(*fields(source,final))
        assert not eg[0][1]-eg[1][0] and not eb[0][1]-eb[1][0]
        vals=[(5,eb[0][0]),(6,eb[0][1]),(10,eb[1][1]),(0,eg[0][0]),
              (3,eg[0][1]),(15,eg[1][1]),(16,em[0]),(19,em[1])]
        if not final:
            for k,z in vals:
                saved=J(ctx.from_dict({(n,y,u,q,1,1):f.fmpq(c)for n,y,u,q,c in source['source_n7'][k]}),
                        z.n,-4)
                assert not z-saved,(k,z,saved)
                assert not z-z.mixed7(),k
            assert not eg[0][0].legendre2() and not em[0].legendre2()
            print(tag,'independent sources at n=7 match, both P2 projections zero',flush=True)
        else:
            assert not any(z for k,z in vals)
            print(tag,'all circular components vanish through n=7',flush=True)

