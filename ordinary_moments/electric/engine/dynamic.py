"""Angular projection and exact rational inversion of the radial equations."""
from model import *
gZ=2*z/(unit-2*z)

def sph(v):
    # normalized angular tensor columns with S^m/2 suppressed.
    ret={}
    for i in I:
        for j in range(i,4):
            yv=v[0][i][j].norm()
            if not yv:continue
            assert yv.b>=-4
            for (k,y,a,t),w in (yv.p*g0.sp(yv.b+4)).terms():
                ret[(4*i+j,int(y),int(k),int(a),int(t))]=w
    return ret

def indep(cols,rows):
    a=fl.fmpq_mat([[v.get(key,0)for v in cols]for key in rows])
    rr,r=a.rref()
    return [next(j for j in range(len(cols)) if rr[i,j]) for i in range(r)]

@lru_cache(None)
def angular_engine(top):
    trees={};vecs=[];owner=[];rows=set()
    for l in range(2,top+1):
        forms,ids,ks=template(l); tree={}; allv=[]
        for p,it in enumerate(ids):
            for di,vv in enumerate(it):
                for k in ks:
                    v={(i,y):x for (i,y,j,a,t),x in vv.items() if j==k}
                    if not v:continue
                    rows.update(v)
                    tree[p,di,k]=v;allv.append(v)
        kee=indep(allv,sorted(rows))
        vecs.extend([allv[j]for j in kee]);owner.extend([l]*len(kee))
        trees[l]=tree
    rows=sorted(rows)
    mat=fl.fmpq_mat([[v.get(key,0)for v in vecs]for key in rows])
    assert mat.rank()==len(vecs)
    left=(mat.transpose()*mat).inv()*mat.transpose()
    coeff={};lx={l:[i for i,k in enumerate(owner)if k==l]for l in trees}
    for l,tree in trees.items():
        coeff[l]={}
        for key,v in tree.items():
            row=left*fl.fmpq_mat([[v.get(s0,0)]for s0 in rows])
            assert not any(row[i,0] for i,o in enumerate(owner)if o!=l)
            for ii,id1 in enumerate(lx[l]):
                if row[id1,0]:coeff[l][(*key,ii)]=row[id1,0]
    return mat,left,rows,lx,coeff

def forcing(h,top):
    mat,left,rows,lx,coeff=angular_engine(top)
    z0=sph(h)
    assert all((i,y)in rows and a==0 and t<8 for i,y,j,a,t in z0),next(((i,y,j,a,t)for i,y,j,a,t in z0 if (i,y)not in rows or a or t>=8),None)
    ls=sorted({(j,t)for i,y,j,a,t in z0})
    x=fl.fmpq_mat([[z0.get((i,y,j,0,t),0)for j,t in ls]for i,y in rows])
    hh=left*x
    if mat*hh!=x:
        res=x-mat*hh
        raise ValueError(('angular residual',next((rows[j],ls[k],str(res[j,k])) for j in range(res.nrows())for k in range(res.ncols()) if res[j,k])))
    return {l:{(i,j,t):hh[row,k]for i,row in enumerate(v)for k,(j,t)in enumerate(ls)if hh[row,k]}for l,v in lx.items()}

def solve_l(l,d,top,tar,options,verbose=False):
    forms=template(l)[0]
    coef=angular_engine(top)[-1][l]
    bb=basis(d,*options)
    cols=[]; ids=[];allrows=set(tar)
    for p,f in enumerate(forms):
        for i,(v,pp)in enumerate(bb):
            q={}
            for (p0,di,shift,ii),mul in coef.items():
                if p0!=p:continue
                for j,t,rr in pp[di]:
                    if j+shift>D:continue
                    ky=(ii,j+shift,t)
                    q[ky]=q.get(ky,0)+mul*rr
            cols.append(q);ids.append((p,i));allrows.update(q)
    rr=sorted(allrows)
    dim=len(cols)
    a=fl.fmpq_mat(len(rr),dim+1)
    rowid={k:i for i,k in enumerate(rr)}
    for j,q in enumerate(cols):
        for k,yv in q.items():a[rowid[k],j]=yv
    for k,r in tar.items():a[rowid[k],dim]=-r
    red,rank=a.rref()
    if verbose:fp('matrix l',l,len(rr),dim,'rank',rank)
    ret=[zero for g in forms];piv=[]
    for i in range(rank):
        j=next(j for j in range(dim+1)if red[i,j])
        if j==dim:raise ArithmeticError(('no harmonic solution',l,d,options))
        piv.append(j)
        if red[i,dim]:
            p,k=ids[j]
            ret[p]=ret[p]+bb[k][0]*red[i,dim]
    out=empty()
    for v,h in zip(ret,forms):out=plus(out,scale(h,v))
    if verbose:fp('nulls',len(cols)-len(piv),[ids[t]for t in range(dim)if t not in piv], 'degrees',dep(out))
    return out
