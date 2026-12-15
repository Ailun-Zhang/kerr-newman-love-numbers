"""Build and solve radial monomial systems. Check all ten Ricci components exactly."""
from ef import *
@lru_cache(None)
def op(l,j):
    """Ricci projection of r^n. Each power-shift row polynomial is quadratic in n."""
    m=min(1,l);e=EF(m,1)
    d={}
    for n in range(3):
        c=[nil]*6;c[j]=F(1,n)
        a=proj(e.put((0,1,0),perturb(l,m,c)),m)
        assert set(a)<={l}
        for (row,k,w),v in a.get(l,{}).items():
            assert w==0
            d.setdefault((row,k-n),[0,0,0])[n]=v
    return [(i,k,a,b-a-Q(1,2)*(c-2*b+a),Q(1,2)*(c-2*b+a)) for (i,k),(a,b,c) in d.items()]

def col(l,j,n,w):
    v={}
    for i,k,A,B,C in op(l,j):
        for h,e in enumerate((A+B*n+C*n*n,(B+2*C*n)*w,C*w*(w-1))):
            if e: v[i,n+k,w-h]=e
    return v
def solve(l,odd,rhs,lo=-3,hi=7,logs=0,fixed=None,report=False):
    if fixed is None: fixed={}
    if odd: unknowns=(4,5) if l>1 else (4,)
    else: unknowns=(0,1,2,3) if l>1 else ((0,1,2,3) if l==1 else (0,1))
    columns={}
    for j in unknowns:
        for n in range(lo,hi+1):
            for w in range(logs+1):
                columns[j,n,w]=col(l,j,n,w)
    eq={}
    def addrow(key,num,val):
        eq.setdefault(key,{})[num]=val
    for t,(k,values) in enumerate(columns.items()):
        for a,v in values.items():addrow(a,t,v)
        if k in fixed:
            addrow(('fix',k),t,1);addrow(('fix',k),len(columns),fixed[k])
    for a,v in rhs.items():addrow(a,len(columns),-v)
    M=f.fmpq_mat(len(eq),len(columns)+1)
    for i,vals in enumerate(eq.values()):
        for j,v in vals.items():M[i,j]=v
    T,rank=M.rref()
    vars=list(columns.keys())
    nz={}
    piv=set()
    for i in range(rank):
        j=next((jj for jj in range(len(columns)+1) if T[i,jj]),None)
        if j==len(columns): return None
        piv.add(j)
        if T[i,len(columns)]:nz[vars[j]]=T[i,len(columns)]
    free=[vars[j] for j in range(len(columns)) if j not in piv]
    if report or free: print('solve',l,odd,'shape',M.nrows(),M.ncols(),'rank',rank,'free',free,flush=True)
    c=[nil]*6
    for (j,n,w),v in nz.items():
        c[j]=c[j]+F(v*W**w,n)
    return [x.simple() for x in c],free,nz
class Series(EF):
    def __init__(self,lp=2,lq=3,mp=1,mq=1):
        super().__init__(mp,mq)
        self.lp,self.lq=lp,lq
        self.modes={}
        assert not self.residual((1,0,0),kerr1())
    def n(self,k):return self.lp*k[1]+self.lq*k[2]
    def parity(self,k):return self.n(k)
    def step(self,k,logmax=1,lomin=-3,himax=None,external=None,report=False,capture=True):
        if external is None:external={}
        a,p,q=k[0],sum(k[1:]),0
        dim=self.n(k)
        m=self.m(k)

        if himax is None:himax=dim+2
        print('step',k,'dim',dim,'m',m,flush=True)
        src=proj(self.put(k,mat()),m)
        data=self.modes[k]={}
        h=mat()
        for l in sorted(set(src)|({dim} if a==0 and p+q==1 else set())):
            odd=(l+self.parity(k))%2
            rhs=src.get(l,{})
            assert set(j in (5,7) for j,n,w in rhs)<={bool(odd)},(l,odd,rhs)
            fixed={(4 if odd else 0,l+odd,0):external.get(l, -2 if a==0 and p+q==1 else 0)}
            if l==1 and odd: fixed[4,-1,0]=external.get(-1,0)
            if l==1 and not odd:fixed={(3,n,b):0 for n in range(lomin,himax+1) for b in range(logmax+1) if n!=-1}
            if l==0:fixed[0,-1,0]=external.get(-1,0)
            for logs in (logmax,):
                out=solve(l,odd,rhs,lomin,himax,logs,fixed,report)
                if out is not None:break
            if out is None: raise RuntimeError('inconsistent',k,l,odd,len(rhs),logs)
            c,free,nz=out
            assert not free,(k,l,free)
            if capture: data[l]=c
            if getattr(self,"grade_check",False):
                for hidx,component in enumerate(c):
                    if not component:continue
                    assert component.c==0 and not any(component.p.degrees()[2:]),(k,l,hidx,component)
                    assert component.a+component.p.degrees()[0]+a<=dim+int(hidx>=4),(k,l,hidx,component)
            print('  ',l,'ax' if odd else 'pol','nrange',min([n for j,n,w in nz] or [0]),max([n for j,n,w in nz] or [0]),'log',logs,'nnz',len(nz),flush=True)
            if report:
                print('   ',c)
            h=addmat(h,perturb(l,m,c))
        err=self.residual(k,h)
        if err:raise RuntimeError('Ricci residual',k,list(err),list(err.values())[0])
        return data
    def run(self,maxkey=(1,2,1),**kwargs):
        for k,_ in sorted(splits(maxkey),key=lambda e:(sum(e[0]),e[0])):
            if k in (O,(1,0,0)):continue
            self.step(k,**kwargs)
        return self

def kerr2():
    h=mat()
    h[0][0]=F(2*Z**2,-3)
    h[2][2]=F(-Z**2,0,-1)
    h[3][3]=(1+2*ri*D)*D
    return h

def add(q,k,v):
    if v: q[k]=q.get(k,0)+v
    if k in q and not q[k]: del q[k]

def denom(q,row,n,w,b,p,v,B):
    for i in range(B-b+1):
        add(q,(row,n+i,w,p),v*math.comb(B-b,i)*(-2)**(B-b-i))

def geuler(p):return (r*p.diff(1,0)).simple()
def gcol(l,fields,B):
    out={}
    for j,poly in fields.items():
        a=geuler(poly);b=geuler(a)
        for i,k,A,C,E in op(l,j):
            t=(poly*A+a*C+b*E).simple()
            for (n,z,w,p,t3,n3,h),v in t.expand(full=True).items():
                assert z==0
                denom(out,i,n+k,w,h,(p,t3,n3),v,B)
    return out
def reg(poly,j):
    # horizon regular (p − j−1 Taylor polynomial)/(r−2)^j
    d=F(poly);fix=F()
    for b in range(j):
        val=horizon(d)
        fix+=F(val/Q(math.factorial(b)),0,0,b)
        d=d.diff(1,0)
    return ((F(poly)-fix)*F(1,0,0,-j)).simple()
def series_prod(s,t,N):
    return [sum((s[j]*t[i-j] for j in range(i+1)),Q(0)) for i in range(N+1)]
def at_two(poly,N):
    # trunctated series of p in (r−2)
    one=[Q(1)]+[Q(0)]*N
    rr=[Q(2)]+([Q(1)]+[Q(0)]*(N-1) if N>0 else [])
    L=[Q(0)]+[Q((-1)**(k+1),k*2**k) for k in range(1,N+1)]
    P=[Q(0)]+[Q((-1)**k,k*k*2**k) for k in range(1,N+1)]
    T=[Q(0)]+[Q((-1)**k,k**3*2**k) for k in range(1,N+1)]
    LL=series_prod(L,L,N)
    NN=[Q(0)]+[LL[k]/k for k in range(1,N+1)]
    ans=[Q(0)]*(N+1)
    for (i,z,w,p,t,n),v in poly.terms():
        assert not z
        u=one
        for var,b in ((rr,i),(L,w),(P,p),(T,t),(NN,n)):
            for _ in range(b):u=series_prod(u,var,N)
        ans=[x+v*y for x,y in zip(ans,u)]
    return ans
def horizon(d):
    if not d or d.c>0:return Q(0)
    v=at_two(d.p,-d.c)
    assert not any(v[:-1]),(d,v)
    return v[-1]*Q(2)**d.a
def zbasis(l,odd,lo=-6,hi=9,poles=4,weight=3):
    fields=((4,5) if l>1 else (4,)) if odd else (0,1,2,3)
    fixed=(4 if odd else 0,l+odd,0)
    entry=[one,W]
    if weight>=2:entry.extend([W**2,P])
    cols={}
    if weight>=3 and l>1:
        tidal=solve(l,odd,{},lo,hi,0,{fixed:1})
        assert tidal and not tidal[1]
        for u,pol in enumerate((W**3,W*P,T3,N3)):
            cols['top',u]={j:x*pol for j,x in enumerate(tidal[0]) if x}
    for j in fields:
        if l==1 and j==3:
            cols[j,-1,0]={j:F(1,-1)}
            continue
        for n in range(lo,hi+1):
            for w,p in enumerate(entry):
                if l==1 and odd and (j,n,w)==(4,-1,0):continue
                if (j,n,w)!=fixed or (l==1 and not odd): cols[j,n,w]={j:F(p,n)}
        for u,p in enumerate(entry[1:]):
            for b in range(1,poles+1):cols[j,'reg',u,b]={j:reg(p,b)}
    return cols

def zsolve(l,odd,rhs,lo=-6,hi=9,poles=4,weight=3,show=True,apply=True):
    cols=zbasis(l,odd,lo,hi,poles,weight)
    B=max([poles+2]+[k[-1] for k in rhs])
    basis=list(cols.keys())
    linop=[gcol(l,c,B) for c in cols.values()]
    target={}
    for (i,n,w,p,t3,n3,h),v in rhs.items():denom(target,i,n,w,h,(p,t3,n3),-v,B)
    rows={k:j for j,k in enumerate(set(target).union(*(set(c) for c in linop)))}
    M=f.fmpq_mat(len(rows),len(cols)+1)
    for j,c in enumerate(linop+[target]):
        for k,v in c.items(): M[rows[k],j]=v
    T,rank=M.rref()
    ans={}; pivots=[]
    for i in range(rank):
        j=next(j for j in range(len(cols)+1) if T[i,j])
        if j==len(cols):return None
        pivots.append(j)
        if T[i,len(cols)]:ans[basis[j]]=T[i,len(cols)]
    if show:
        print('Solved',l,'odd',odd,'shape',len(rows),len(cols),'rank',rank,'extra',{k:v for k,v in ans.items() if k[0]=='top' or k[1]=='reg'},flush=True)
    assert rank==len(cols), (l,rank,len(cols))
    check={};fields={}
    for k,v in ans.items():
        for j,pol in cols[k].items():fields[j]=fields.get(j,nil)+pol*v
    assert gcol(l,fields,B)==target
    res=[fields.get(j,nil).simple() for j in range(6)]
    for field in res:horizon(field)
    return res
def zstep(s,k,**options):
    src=proj(s.put(k,mat()),s.m(k),full=True)
    data=s.modes[k]={}
    h=mat()
    for l,rhs in sorted(src.items()):
        odd=(l+s.n(k))%2
        out=zsolve(l,odd,rhs,**options)
        if out is None:raise RuntimeError('Inconsistent',k,l,len(rhs))
        data[l]=out
        h=addmat(h,perturb(l,s.m(k),out))
    err=s.residual(k,h)
    if err:raise RuntimeError('zstep Ricci',k,list(err),list(err.values())[0])
    print('10 Ricci components vanish at',k,flush=True)
    return data
