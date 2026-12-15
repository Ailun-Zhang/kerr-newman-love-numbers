"""Point multipole matching in the canonical stationary BL angular gauge.
Independent exterior recurrence from low-mode boundary data. No mixed r^-3
real k=2 datum is taken from the horizon source in the point solution.
"""
import os,pathlib,sys
sys.dont_write_bytecode=True
import blmap as ef
os.environ['USE_Q']='0'
os.environ.pop('USE_U',None)
import stationary as bl
q=bl.f.fmpq
def spec(args):
    return {(i,0):q(v) for i,v in args.items() if v}
linear={
    0:{2:{(2,0):{0:-3}},1:{(1,4):{}},0:{(0,0):{}},-1:{(0,0):{2:'6'}},
       -2:{(1,4):{1:'8/5'}},-3:{(2,0):{2:'32/7'}},-4:{(3,4):{}},-5:{(4,0):{2:-8}}},
    2:{2:{(2,0):{0:-1}},-3:{(2,0):{1:'16/15',2:'80/21'}},-4:{(3,4):{2:'32/27'}},-5:{(4,0):{2:'-8/3'}}}}
def recurse(m,source=None,cprofile=0):
    d=2 if source is None else 4
    spec0=linear[m] if d==2 else {
        4:{(4,0):{}},3:{(3,4):{}},2:{(2,0):{}},
        -3:{(2,0):{1:q(3904,245),2:q(256,15)*(q(1,5)+cprofile)}}}
    res=bl.empty() if source is None else source
    val=bl.empty();log=bl.empty();rows={}
    for n in range(8):
        k=d-n
        fixed={nm:spec(w) for nm,w in spec0.get(k,{}).items()}
        ans,free,t,lg=bl.solve(bl.level(res,n),k,m,max(4,d+n),fixed,d==4 and k==-3)
        assert all(col[1] in (6,8) for col in free),(k,free)
        row=bl.scale(ans,bl.z**n)
        val=bl.plus(val,row)
        res=bl.plus(res,bl.eq(row,d,m))
        rows[k]=t
        if lg:
            assert list(lg)==['g'] and lg['g'].p[(0,0,2,0)]==q(256,15),lg
            log=bl.scale(bl.generator('g',2,2),bl.z**n*lg['g'])
            # Mixed logarithm at final order. Extra derivative of the flat indicial operator.
            extra=bl.scale(bl.plus(bl.eq(log,d+1,m),bl.scale(bl.eq(log,d-1,m),-1)),q(1,2))
            res=bl.plus(res,extra)
            assert not bl.level(bl.eq(log,d,m),n)
        assert not bl.level(res,n)
    return val,log,rows
def bg_expand(v,m):
    """External BL conversion with H=log(r/2), formal T3=pi^2."""
    f=ef.F
    P=-f(ef.T3)/6-f(ef.W**2)/2+sum((f(2**k*(q(1,k*k)+ef.W/k),-k) for k in range(1,19)),ef.nil)
    w=ef.truncate(v,-6)
    out=ef.nil
    for (n,j,k,p,u,s),val in w.p.terms():
        assert not s
        row=f(val*ef.Z**j*ef.W**k*ef.T3**u,n+w.a,w.b+m//2)
        for _ in range(p):row=ef.truncate(row*P,-6)
        out+=row
    return out.simple()
def actual(data,p0,q0):
    m=2*q0;d=2*(p0+q0)
    mult=-(q(-3,2)**p0)*(q(-1,2)**q0)
    matrix=[]
    for i in range(4):
        rr=[]
        for j in range(4):
            normal=d+int(i>1)+int(j>1)
            vals=[]
            for b in range(3):
                v=data[b,p0,q0][i][j]
                if p0*q0:
                    if b>=1:v-=data[b-1,0,1][i][j]*q(628,315)
                    if b==2:v-=data[0,0,1][i][j]*ef.F(q(32,945)-q(16,9)*ef.T3)
                vals.append(bg_expand(v,m)*mult*ef.F(1,-normal))
            bb=min([v.b for v in vals if v]+[0])
            parts=[{},{}]
            for b,v in enumerate(vals):
                pol=v.p*ef.DD**(v.b-bb)
                for (n,jj,k,px,t,u),w in pol.terms():
                    z=-n-v.a
                    if z>7:continue
                    assert z>=0 and not(t or u or px) and k<2,(p0,q0,b,i,j,n,jj,k,t,u,z,w)
                    key=(z,jj,b,0)
                    parts[k][key]=parts[k].get(key,0)+w
            rr.append(tuple(bl.F(bl.ctx.from_dict(p),bb).norm() for p in parts))
        matrix.append(rr)
    return matrix
def to2(v):
    return bl.F(bl.ctx.from_dict({k:w for k,w in v.p.terms() if k[2]<=2}),v.b).norm()
def compare(data,p,j,ans):
    actualm=actual(data,p,j);D=[v[0] for v in ans[:2]]
    diff={}
    for a in range(2):
        for i in range(4):
            for k in range(i,4):
                d=to2(actualm[i][k][a]-D[a][i][k])
                if d:diff[a,i,k]=d
    return diff
def run():
    m,_=ef.blfields(ef.getmetric(alpha=0),lo=-15)
    l0,l2=recurse(0),recurse(2)
    for i,opt in enumerate([l0,l2]):
        disp=compare(m,1-i,i,opt)
        print('linear differences',i,disp,flush=True)
        assert not disp
    source=bl.cross(l0[0],l2[0],0,2)
    for cprofile in (q(0),q(1,12),q(-1,12),q(-8,15),q(-8,15)+q(1,12),q(-8,15)-q(1,12)):
        out=recurse(2,source,cprofile)
        diff=compare(m,1,1,out)
        C=-q(50651,83349)+q(16,45)*cprofile
        term=bl.scale(bl.generator('g',2,2),-48*C*bl.u**2*bl.z**7)[0]
        mode='action' if cprofile<q(-1,4) else 'source'
        lam=12*(cprofile+(q(8,15) if mode=='action' else q(0)))
        print(mode,'lambda',lam,'C02',C,'conformal contact amplitude',-48*C,flush=True)
        for i in range(4):
            for j in range(i,4):
                assert not (diff.get((0,i,j),bl.zero)-term[i][j])
                assert not diff.get((1,i,j))
    print('PASS all metric components, both applied legs and six UV subtraction schemes.')
if __name__=='__main__':run()

