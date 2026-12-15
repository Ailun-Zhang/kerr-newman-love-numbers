"""Final-order exact solution with analytic dilogarithmic radial basis.
At the current order nonlinear sources are known. Solve the full projected linear
system, allowing span P=Li_2(1-r/2) times the regular zero mode, and
F_j=(log(r/2)-Taylor_{j-1}log(r/2))/(r-2)^j at each field entry. """
from solve import *
import collections
def add(q,k,v):
    if v: q[k]=q.get(k,0)+v
    if k in q and not q[k]: del q[k]
def scalecombine(q,s,t):
    for k,v in s.items(): add(q,k,v*t)
def Euler(poly):
    # n,w,b,p for r^n log(r/2)^w (r−2)^{−b} Li2(1−r/2)^p
    r={}
    for (n,w,b,p),v in poly.items():
        add(r,(n,w,b,p),n*v)
        add(r,(n,w-1,b,p),w*v)
        add(r,(n+1,w,b+1,p),-b*v)
        add(r,(n+1,w+1,b+1,p-1),-p*v)
    return r
def regular(j):
    f={(0,1,j,0):1}
    for k in range(1,j):f[0,0,j-k,0]=Q((-1)**k,k*2**k)
    return f
def denom(q,row,n,w,b,p,v,B):
    for i in range(B-b+1):
        add(q,(row,n+i,w,p),v*math.comb(B-b,i)*(-2)**(B-b-i))
def column(l,fields,B):
    out={}
    for j,poly in fields.items():
        a=Euler(poly);b=Euler(a)
        for i,k,A,C,E in op(l,j):
            t={};scalecombine(t,poly,A);scalecombine(t,a,C);scalecombine(t,b,E)
            for (n,w,h,p),v in t.items(): denom(out,i,n+k,w,h,p,v,B)
    return out
def lin(q):
    return {(i,n,w,p):v for (i,n,w,p),v in q.items() if v}
def build(l,odd,lo,hi,logs,poles):
    fields=(4,5) if odd else (0,1,2,3)
    fixed=(4 if odd else 0,l+odd,0)
    cols={}
    for j in fields:
        for n in range(lo,hi+1):
            for w in range(logs+1):
                if (j,n,w)!=fixed:
                    cols[j,n,w]={j:{(n,w,0,0):1}}
        for b in range(1,poles+1):cols[j,'F',b]={j:regular(b)}
    tidal=solve(l,odd,{},lo,hi,0,{fixed:1})
    assert tidal and not tidal[1]
    T={}
    for (j,n,w),v in tidal[2].items():
        T.setdefault(j,{})[n,w,0,1]=v
    cols['P']=T
    return cols
def solve_ext(l,odd,rhs,lo=-6,hi=9,logs=2,poles=3,show=True):
    B=poles+2
    cols=build(l,odd,lo,hi,logs,poles)
    basis=list(cols.keys())
    linop=[column(l,c,B) for c in cols.values()]
    target={}
    for (i,n,w),v in rhs.items():denom(target,i,n,w,0,0,-v,B)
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
        print('Extended',l,'odd',odd,'shape',len(rows),len(cols),'rank',rank,'extra',{k:v for k,v in ans.items() if k=='P' or k[1]=='F'},flush=True)
    assert rank==len(cols)
    check={};fields={}
    for k,v in ans.items():
        for j,pol in cols[k].items():scalecombine(fields.setdefault(j,{}),pol,v)
    assert column(l,fields,B)==target
    return ans,fields
def finalstep(s,k,**kw):
    src=proj(s.put(k,mat()),s.m(k))
    results={}
    for l,rhs in sorted(src.items()):
        odd=(l+s.n(k))%2
        out=solve_ext(l,odd,rhs,**kw)
        if out is None: print('Inconsistent',k,l,flush=True);continue
        results[l]=out[1]
    return results
def prepare(k,mp=1,mq=1,lp=2,lq=3,alpha0=0,alpha1=1,beta0=0,beta1=0,extra=None):
    from spin2 import kerr2
    s=Series(lp,lq,mp,mq)
    if k[0]>=2: assert not s.residual((2,0,0),kerr2())
    for b,_ in sorted(splits(k),key=lambda e:(sum(e[0]),e[0])):
        if b[1]+b[2]==0 or b==k:continue
        ext={}
        if b[0]==1 and b[1]+b[2]==1 and s.n(b)==2:
            m=s.m(b)
            if m==1:ext={1:alpha1,-1:beta1}
            if m==0:ext={1:alpha0,-1:beta0}
        if extra and b in extra:ext.update(extra[b])
        s.step(b,logmax=2,lomin=-6,external=ext)
    return s
