"""Quick exact checks of the finite scalar, frame identities and profile transfer.
This uses only SymPy and the committed radial functions. For the metric use reproduce.py.
"""
from pathlib import Path
import json
import sympy as s
r,H,P,t,w=s.symbols('r H P t w')
raw=json.loads((Path(__file__).resolve().parent/'data'/'ring_fields.json').read_text())
rec={n:{k:s.sympify(v,locals={'r':r,'H':H,'P':P}) for k,v in row.items()} for n,row in raw.items()}
def c5(expr):
    """r^(-5), with H=log(r/2) kept independent. P=Li2(1-r/2)."""
    p=-H**2/2-s.pi**2/6+sum((2/r)**j*(H/j+s.Rational(1,j*j)) for j in range(1,15))
    temp=s.together(expr.subs(P,p))
    n,d=map(s.expand,temp.as_numer_denom())
    k=s.degree(n,r)-s.degree(d,r)
    assert k<=3
    b={}
    deg=int(s.degree(d,r))
    for j in range(int(k),-6,-1):
        z=n.coeff(r,deg+j)-sum(d.coeff(r,deg+j-i)*a for i,a in b.items())
        b[j]=s.expand(z/d.coeff(r,deg))
    return b.get(-5,0)
def test():
    s0,s1,s2=rec['static'],rec['half'],rec['compensated']
    dyn=rec['frequency']['intensity1']
    for k in ('intensity2','weighted2'):
        assert s.cancel(s2[k]-s0[k]-4*dyn)==0
        assert s.cancel(s1[k]-(s0[k]+s2[k])/2)==0
    assert c5(dyn)==-s.Rational(752,225)-64*H/15
    for n,row in [('static',s0),('half',s1),('compensated',s2)]:
        f=1-2/r
        assert s.cancel(row['base0']-f*f)==0
        assert s.cancel(row['intensity2']-row['weighted2']-row['base2']*row['intensity0']/f**2)==0
        assert all(c5(row[k])==0 for k in ('base0','base2','intensity0'))
        print(n,'intensity',c5(row['intensity2']),'weighted',c5(row['weighted2']))
    assert c5(s2['intensity2'])==-s.Rational(5224,135)
    assert c5(s2['weighted2'])==s.Rational(16,135)
    assert c5(s0['intensity2'])==-s.Rational(17096,675)+256*H/15
    assert c5(s0['weighted2'])==s.Rational(9104,675)+256*H/15
    print('frequency intensity',c5(dyn))
    # A finite-radius stencil kills powers 1,...,8 in y^(-5) delta I.
    h=s.Rational(3,2)
    poly=s.prod(t-h**i for i in range(1,9))
    weights=[poly.expand().coeff(t,i)/poly.subs(t,1) for i in range(9)]
    for j in range(9):
        assert sum(v*h**(i*j) for i,v in enumerate(weights))==int(j==0)
    assert sum(v*h**(-i) for i,v in enumerate(weights))==(1-h**(-9))/(1-h**(-1))
    # Smooth cutoff profiles at a common half-height radius and fixed length subtraction.
    p=t*(1-t)*(2*t-1)**2
    c=s.integrate(s.cancel(p/(4*t*(1-t))),(t,0,1))
    assert c==s.Rational(1,12)
    beta=-s.Rational(16,45)
    g=(s.log(r)+1+w*c)/r
    moment=s.simplify(r**3*(s.diff(g,r,2)-s.diff(g,r)/r)/3-s.log(r))
    assert s.expand(moment-w/12+s.Rational(1,3))==0
    rawmetric=-s.Rational(1414451,2083725)
    for name,bulk in [('action',moment),('differentiated source',w*c+s.Rational(1,5))]:
        C=s.expand(rawmetric-beta*bulk)
        assert s.diff(C,w)==s.Rational(4,135)
        assert s.expand(-48*C-48*beta*bulk+48*rawmetric)==0
        print(name,'boundary coefficient',C)
    # TT test. Three transverse electric plane waves, frequencies nu,nu,-2nu.
    j,k,l,nu=s.symbols('j k l nu')
    T=s.diag(1,-1,0);U=s.diag(0,1,-1)
    E=nu**2*((j+k)*T+4*l*U)/2
    F=s.trace(E**3)-E[2,2]*s.trace(E**2)/2
    assert s.diff(F,j,k,l)==4*nu**6
    assert s.expand((s.Rational(4,135)+c*beta)*s.diff(F,j,k,l))==0
    print('PASS scalar, stationary-frequency comparison, local projection and counterterm tests')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O.')
    test()

