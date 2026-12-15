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
            for logs in range(logmax+1):
                out=solve(l,odd,rhs,lomin,himax,logs,fixed,report)
                if out is not None:break
            if out is None: raise RuntimeError('inconsistent',k,l,odd,len(rhs),logs)
            c,free,nz=out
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
