"""4D Einstein--Maxwell solution with a mixed incident octupole; charge by Ernst lift.
Uses b=1 and real q, A and B (the applied seed mass and electric octupoles). All stationary fields
satisfy the unclipped four-dimensional equations to the chosen order in u=ia on the ingoing seed.
No input from the separated or asymptotic cubic predictions in this solve.
"""
from gravity import *
from itertools import product
rho=R(os.getenv('HOLE_Q','3/5')); ag=R(os.getenv('G_IN','1'));be=R(os.getenv('E_IN','-2/3'))
ac=R(os.getenv('CORRECT_DIPOLE','1'));name0=os.getenv('MIX_TAG','kn')
def pext():
    return plus(scale(ext(),ag),plus(scale(external(),be),scale(el(1,1),ac*4*u*u*ag*rho*z*z/5)))
@lru_cache(None)
def makeall(l,m):
    if l<m:return [],[],[]
    forms=[signed_shape(j,l,m) for j in ([4,5]if (l-m)%2 else [0,1,2,3])]
    forms+=[shape(j,l,m)for j in ([8]if (l-m)%2 else [6,7])]
    ids=[]
    for field in forms:
        p,q,r=[ow0(eq(field,k,m),0) for k in [0,1,-1]]
        v=scale(plus(q,scale(r,-1)),R(1,2))
        y=plus(scale(plus(q,r),R(1,2)),scale(p,-1))
        ids.append([sph0(row)for row in [p,v,y]])
    ks=sorted({int(k)for cc in ids for vv in cc for i,r,k,a,t in vv})
    return forms,ids,ks
em.make=makeall
def tri(j):return [(a,b,j-a-b)for a in range(j+1)for b in range(j+1-a)]
def stationary(fields,cond=True):
    # Fields may be raw polynomials or the expanded series with independent tags.
    # The quotient geometry is unaffected by the charge boost.
    q={0:g0.bg}
    for n,h in enumerate(fields,1):
        extend(q,n,*h,3*n,n)
        if cond:assert no(calc(q,n,3*n,n))
    vol={0:g0.sig}
    kv={i:g0.curl(q[i][0][0],3*i,i)for i in q}
    ups={j:g0.addm(*(mm(mm(q[r][2],kv[s1]),q[t][2]) for r,s1,t in tri(j)))for j in q}
    tr=mat(lambda i,j:F(int(i==j))+(u*z/delta if i==3 and j==1 else zero))
    def gm(j):
        def comp(k,l):return sum((q[a][0][k][0]*q[b][0][0][l]-q[a][0][0][0]*q[b][0][k][l] for a,b in parts0(j)),zero).norm()
        t=mm(mm(ch.transpose(tr),sym(comp)),tr)
        return {ij:(t[ij[0]][ij[1]]*phase(j)).norm()for ij in ch.matkeys()}
    gamma={j:gm(j)for j in q}
    A={0:zero};B={0:zero};x={0:z/(1-z+u*z*c)};e={0:zero}
    ee={0:2/(1+x[0])}
    for j in range(1,len(fields)+1):
        vol[j]=sum((vol[a]*g0.tr(q[b][2],q[t][0])*t for a,b,t in tri(j)if t),zero)/(2*j)
        upE=g0.addm(*(g0.mulm(q[a][7],vol[b]) for a,b in parts0(j)))
        upK=g0.addm(*(g0.mulm(ups[a],vol[b]) for a,b in parts0(j)))
        p=-q[j][1][0];h=-upE[1][2]/j
        A[j]=(p+h).norm();B[j]=(p-h).norm()
        def add(i):return sum((A[a]*g0.der(B[b],3*b,i,b)-B[a]*g0.der(A[b],3*b,i,b) for a,b in parts0(j) if a*b),zero)
        t=(upK[1][2]+add(3))/j
        for i,k,l in ((1,2,3),(2,3,1)):
            rel=(g0.der(h,3*j,i,j)+upE[k][l]).norm()
            assert not rel,('dual',j,i,show(rel))
            rel=(g0.der(t,3*j,i,j)-upK[k][l]-add(i)).norm()
            assert not rel,('twist',j,i,show(rel))
        ee[j]=(q[j][0][0][0]+t-sum((A[a]*B[b]for a,b in parts0(j)),zero)).norm()
        x[j]=(-sum((ee[a]*(x[b]+int(not b))for a,b in parts0(j)if a),zero)/ee[0]).norm()
        e[j]=sum((A[a]*(x[b]+int(not b))for a,b in parts0(j)),zero).norm()
    return gamma,{j:(x[j]*phase(j)).norm()for j in x},{j:(e[j]*phase(j)).norm()for j in e}
def readchart(fields):
    gg,x0,z0=stationary(fields)
    n=len(fields)
    d={i:3*i.bit_count() for i in range(2**n)}
    m={i:i.bit_count() for i in d}
    g={i:{p:(val*math.factorial(j)).norm()for p,val in gg[j].items()}for i,j in m.items()}
    x={i:(x0[j]*math.factorial(j)).norm()for i,j in m.items()}
    e={i:(z0[j]*math.factorial(j)).norm()for i,j in m.items()}
    W={};tangent={};ct={}
    result={}
    for r in range(1,n+1):
        j=(1<<r)-1
        h,p=ch.direct(g,x,d,m,W,j)
        a,pe=ch.direct(g,e,d,m,W,j)
        y0=ch.direction_correction(tangent,j)
        h=ch.plus3(h,ch.liebase(g[0],y0,d[j],m[j]))
        p+=ch.coord_increment(x[0],0,0,y0)
        v,ct[j]=ch.solve(g[0],x[0],h,(p+rho*pe).norm(),d[j],m[j])
        v2=[(a+b).norm()for a,b in zip(v,y0)]
        for s0,r0 in m.items():
            if r0==r:tangent[s0]=v;W[s0]=v2
        rr=p+ch.coord_increment(x[0],0,0,v)
        result[r]=(cols(rr/math.factorial(r),3*r,r),cols(pe/math.factorial(r),3*r,r))
    return result
@lru_cache(None)
def hcol(l,m):
    v=el(l,m,odd=bool((l-m)%2))
    q=(((1+z/(1-z+u*z*c))*(-v[1][0]-g0.sig*mm(mm(ik,g0.curl(v[1],l,m)),ik)[1][2]/m))*phase(m)).norm()
    return cols(q,l,m)
def check1(pair):
    g,e=pair
    assert not k(g,3,3)-ag and not k(e,3,3)-be
    assert not k(g,3,1)+16*u*u*ag/25,show(k(g,3,1))
    assert not k(e,3,1)-(4*be+20*rho*ag*ac)*u*u/25,show(k(e,3,1))
    a=ch.pick(g.get(1,zero),5);b=ch.pick(e.get(1,zero),5)
    assert not a+rho*b
    assert not b-2*u**3*(8*be/25+4*rho*ag*ac/5)/3,show(b)
def cal(fields):
    res=readchart(fields)
    n=len(fields);d=3*n
    check1(res[1])
    v=res[n]
    if n==3:
        for l in range(6,1,-1):
            for j in range(2):assert not k(res[2][j],6,l)
    h=fields[-1]
    for c1,a in enumerate(v):
        for l in range(d,n-1,-1):
            val=bare(k(a,d,l))
            if not val:continue
            pol=col(l,n) if c1==0 else hcol(l,n)
            b=ch.pick(pol[l],0)
            assert b and b.p.is_constant()
            coeff=-val/b
            for j,p in pol.items():a[j]=ch.strip(a.get(j,zero)+coeff*p*z**(d-l))
            assert not bare(k(a,d,l))
            if n==2:
                field=metric(l,n) if c1==0 else el(l,n,odd=bool((l-n)%2))
                h=plus(h,scale(field,coeff*z**(d-l)))
    return h,v
def compute_full():
    q={0:g0.bg}
    one=pext();extend(q,1,*one,3,1)
    assert no(calc(q,1,3,1))
    hh=solve(q,2)
    h,g=cal([one,hh])
    extend(q,2,*h,6,2)
    assert no(calc(q,2,6,2))
    fp('calibrated both physical controls at all l=2..6')
    H3=solve(q,3)
    (dir0/f'{name0}_{NS}_{D}.json').write_text(json.dumps({k:export(v)for k,v in [('linear',one),('pair',h),('out',H3)]},separators=(',',':')))
    fp('verified field')
def measure_full(name):
    fields=[expand(inp(name,lab)) for lab in ['linear','pair','out']]
    g0.der=lambda v,d,i,m,log=False:ch.deriv(v,d,i,m)
    try:h,v=cal(fields)
    finally:g0.der=eu.deriv
    out={'q':str(rho),'A':str(ag),'B':str(be),'comp':str(ac)}
    for name,a in zip(('g','e'),v):
        M=ch.pick(a[3],13)
        actual=F(ctx.from_dict({p:q for p,q in M.p.terms()if not p[2]%2}))
        print(name,'ordinary even',actual,flush=True)
        out[name]={'all':data(M),'even':data(actual),'raw':{l:data(ch.logd(k(a,9,l)))for l in range(3,10)},'moments':{l:data(ch.pick(a.get(l,zero),10+l))for l in range(3,min(10,D-9))}}
    (dir0/f'{name0}result_{NS}{os.getenv("REPORT_SUFFIX", "")}.json').write_text(json.dumps(out,indent=1)+'\n',encoding='utf8')
if __name__=='__main__':
    if len(sys.argv)==1:compute_full()
    else:measure_full(sys.argv[1])
