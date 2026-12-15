import contextlib,io
"""Independent ORG to RW first-order gauge map and second-order Weyl correction."""
from rw_bridge import *
from rwgauge import puregauge,lie,smodes,vcoeff,scaleg,findrem
from vertex import hmetric
def org(m):
    h=hmetric(m)
    def comp(i,j,k):
        p=h[i][j]
        # +---, psi=-y -> -+++, y, sibling E_m=[-2/3,-1,-2] units
        if not p:return nil
        assert (p.t-m)%2==0
        f=(-1)**((i==3)+(j==3))*[Q(2,3),Q(1),Q(2)][m]/144
        return sum((F(Z**c*f*v,b,(p.t-m)//2) for (a,b,c),v in p.d.items() if a==k),nil).simple()
    return [[[comp(i,j,k) for j in ii] for i in ii] for k in range(3)]
def integ(x):
    y=nil
    for (n,j,k,l,s,t,h),v in x.simple().expand(True).items():
        assert not (j or l or s or t or h)
        if n==-1:y+=F(W**(k+1)*v/(k+1))
        else:
            for u in range(k+1):y+=F((-1)**u*math.factorial(k)//math.factorial(k-u)*W**(k-u)*v/Q((n+1)**(u+1)),n+1)
    assert not (y.diff(1,0)-x)
    return y
def vecadd(x,y):return [(a+b).simple() for a,b in zip(x,y)]
def guess(m,verbose=False,b0=0,b1=0):
    old=org(m);new=[];xi=[]
    with contextlib.redirect_stdout(io.StringIO()):
        s=prepare((2,1,1),mp=m,mq=2,lq=2,alpha0=Q(4,3),beta0=b0,beta1=b1)
    for k in range(3):
        h=old[k]
        for i in range(k):h=addmat(h,lie([base,kerr1(),kerr2()][k-i],xi[i],m))
        g,x=puregauge(h,m)
        vh=vcoeff(g[1][2],g[1][3],m)[1].get(1,nil)
        if vh:
            pot=(integ(-vh*ri*ri)*F(H(1,m))).simple()
            xx=[nil,nil,pot*m,-pot.diff(2,m)]
            x=vecadd(x,xx);g=addmat(g,lie(base,xx,m))
        if m==0:
            # fix K monopole and C monopole with radial and time shifts
            mono=smodes((g[2][2]*D-g[3][3]*Di)*ri*ri/2,m).get(0,nil)
            grr=smodes(g[1][1],m).get(0,nil)
            if mono or grr:
                xx=[integ(-grr/2),-mono*r/2,nil,nil]
                x=vecadd(x,xx);g=addmat(g,lie(base,xx,m))
        new.append(g);xi.append(x)
        rr=s.g[k,1,0]
        err=findrem(addmat(g,scaleg(rr,-1)))
        if verbose:
            print('m',m,'k',k,'x',x)
            if err:
                print('residual')
                for (i,j),v in err.items():
                    if i>j:continue
                    if i==0 and j==0:print('vv',smodes(v,m))
                    elif i==0 and j==2:print('angular',vcoeff(g[0][2]-rr[0][2],g[0][3]-rr[0][3],m))
                    else:print((i,j),v)
            else:print('exact')
    return old,new,xi

def lie_mn(h,X,m,n):
    return [[sum((X[k]*h[i][j].diff(k,n)+h[k][j]*X[k].diff(i,m)+h[i][k]*X[k].diff(j,m)
         for k in ii),nil).simple() for j in ii] for i in ii]
def change(pair):
    m,n=pair
    allm={u:guess(u) for u in set(pair)}
    ans=[mat() for k in range(3)]
    for a,b in set([(m,n),(n,m)]):
        old,new,_=allm[b]
        _,_,xx=allm[a]
        for k in range(3):
            for j in range(k+1):
                h=scaleg(addmat(old[j],new[j]),Q(1,2))
                ans[k]=addmat(ans[k],lie_mn(h,xx[k-j],a,b))
    return extract(ans)
