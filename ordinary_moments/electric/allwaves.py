"""Off-diagonal test using the complete ordinary potential through degree 9.
The data contain x^k Y_k growth logarithms and x^(-k-1) Y_k ordinary terms, with moments evaluated
before any use of the transfer theorem. All spin powers through fourth, in both physical parities.
"""
from pathlib import Path
import json,sys,math,sympy as s
root=Path(__file__).resolve().parent
u,b,t,h=s.symbols('u b Z2 Z4')
F=s.Rational
def coef(l,j):
    f=math.factorial
    return (-1)**j*F(4**l*f(l+j)*f(l-j)*f(l)**2,f(2*l+1)*f(2*l))
def mu(l):
    f=math.factorial
    return F(f(l+3)*f(l-3)*4**l,s.binomial(2*l,l)**2*f(l)**2)
def D(l,n,j):
    if n==l:return 1
    if n>l:return 0
    return (-u)**(l-n)*(F(2*n+1,n+1) if j==1 else F((2*n+1)*(l*(l+1)-n*(n+1)+2),(n+1)*(n+2)))
def trim(x):return s.rem(s.expand(x),u**5,u)
def lam(n,j):
    return trim(coef(n,j)*s.prod(1+(1-F(9,k*k))*u**2 for k in range(1,n+1))*(1+u**2/2-u**4/8-18*t*(u**2-u**4/2)-162*h*u**4))
def get(tab,l):
    # unbarred Re or i Im depending on parity of l
    return sum(u**k*F(val)*{0:1,3:t,5:h}[tag]for k,tag,val in tab[str(l)]if (k+l)%2 and tag!=1)
def check(name,detail=False):
    src=json.loads((root/name).read_text())
    res={}
    for j,slot in [(2,'g'),(1,'e')]:
        raw=src[slot]['raw'];mom=src[slot]['moments']
        grow={l:get(raw,l)for l in range(3,10)}
        for l,entry in grow.items():
            assert l<8 or not entry
            assert not any((k+l)%2==0 for k,tag,val in raw[str(l)]),raw[str(l)]
        al={n:trim(sum((-1)**(l-n)*mu(l)/mu(n)*D(l,n,j)*grow[l] for l in range(n,8)))for n in range(3,8)}
        pred={l:trim(sum(D(l,n,j)*lam(n,j)*al[n] for n in range(3,min(7,l)+1)))for l in range(3,10)}
        err={l:s.expand(get(mom,l)-pred[l])for l in pred}
        print(name,slot,'unmatched powers',[(l,str(v)[:98])for l,v in err.items()if v!=0],flush=True)
        if detail:print('alpha',al)
        res[slot]={'prediction':{l:str(p)for l,p in pred.items()},'error':{l:str(p)for l,p in err.items()}}
        assert not any(err.values())
        # Cubic in-phase decaying log cancels in the measured raw field
        for l in range(3,10):
            assert not any((k+l)%2 and tag==1 for k,tag,val in mom[str(l)]),mom[str(l)]
    return res
if __name__=='__main__':
    report={n.name:check(n.name)for n in sorted(root.glob('*result_4_full.json'))}
    assert len(report)==9
    (root/'allwaves.json').write_text(json.dumps(report,indent=1)+'\n')
