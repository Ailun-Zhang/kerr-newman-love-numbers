"""Portable exact checks for HORIZON.md. Requires SymPy only.
The two .wl files also verify the original full tensor expressions.
"""
import sympy as s
r,y,R,u,L=s.symbols('r y R u lambda')
S=1-y*y;Ar=r*r-u*u;A=R*R-u*u;Sig=r*r-u*u*y*y
sh=Sig.subs(r,R);O=u/A
J=s.Function('J')(y);G=s.Function('G')(y);H=s.Function('H')(y)
U=s.Function('U')(r);P=s.Function('P')(r)
jr={J.diff(y):-L*H,G.diff(y):(2-L)*J}
cj,ce=s.symbols('c_g c_e')
root={U.subs(r,R):0,U.diff(r).subs(r,R):0,P.subs(r,R):0,
      U.diff(r,2).subs(r,R):cj,P.diff(r).subs(r,R):ce,
      U.diff(r,3).subs(r,R):s.Symbol('ug3'),P.diff(r,2).subs(r,R):s.Symbol('pe2')}
def check(v):
    a=s.factor(s.cancel(v))
    assert a==0,a
def horizon(v):
    return v.subs(r,R).xreplace(root)
def field(e):
    z=r-e*u*y;w=r+e*u*y
    n=s.Matrix([1,0,0,u*S]);b=s.Matrix([-e*u,0,Sig/S,e*Ar])
    nn=U*(L*(L-2)*H-2*e*u*(L-2)*J/z)
    nb=(U.diff(r)-U/z-U/w)*(L-2)*J-e*u*(1/z-1/w)*G*U.diff(r)
    bb=G*(U.diff(r,2)-2*U.diff(r)/z)
    h=(nn*n*n.T+nb*(n*b.T+b*n.T)+bb*b*b.T)/w**2
    v=-(L*H*P+e*u*J*P.diff(r))/z
    ay=-J*(w*P.diff(r)-P)/S
    ap=u*S*v-e*S*ay
    return h,s.Matrix([v,0,ay,ap])
def verify(e):
    h,em=field(e)
    co=s.Matrix([1,0,0,O]);ap=s.Matrix([0,0,0,1])
    z=R-e*u*y;w=R+e*u*y

    for v in co.T*h:check(horizon(v))
    check(horizon((co.T*h*co)[0].diff(r)))
    check(horizon(-S/sh*h[2,2]+sh*h[3,3]/(S*A**2)))
    density=A**2/sh*horizon((co.T*h*ap)[0].diff(r))
    prim=-e*A**2*cj*G/w**2
    check(density-prim.diff(y).xreplace(jr))
    check(horizon(co.dot(em)))
    check(horizon(em[3])-e*A*ce*J/z)
    check(A**2/sh*horizon(co.dot(em).diff(r))-(A*ce*J/z).diff(y).xreplace(jr))
    check(Ar*em[0]+u*em[3]+(L*(r+e*u*y)*H+e*u*J)*P)
    print('Helicity',e,'general horizon jet and both primitives PASS')

def modes():
    reflected=s.diag(1,1,-1,1)
    plus,mp=field(1);minus,mm=field(-1)
    # Laurent powers of dy carry the extra minus under y -> -y.
    for parity in [1,-1]:
        repl={H.subs(y,-y):parity*H,J.subs(y,-y):-parity*J,G.subs(y,-y):parity*G}
        for v in reflected*plus.subs(y,-y).xreplace(repl)*reflected-parity*minus:check(v)
        for v in reflected*mp.subs(y,-y).xreplace(repl)-parity*mm:check(v)
    for l in range(1,15):
        p=s.legendre(l,y);j=S*p.diff(y);g=2*y*j-l*(l+1)*S*p
        check(j.diff(y)+l*(l+1)*p);check(g.diff(y)+(l-1)*(l+2)*j)
        for at in [-1,1]:check(g.subs(y,at));check(j.subs(y,at))
    print('Parity and pole checks for ell=1,...,14 PASS')
def charge():
    h,a=s.symbols('h a')
    b=(R**2+a**2)/(2*R);d=R-b;c=(1+h*h)/(1-h*h);sig=2*h/(1-h*h)
    M=c*b;Q=sig*b;K=(M+d)**2+a**2
    e=s.I*a/R;D=(1+c+(1-c)*e)/2
    Cp=D*D.subs(a,-a)
    Ep=(1-c+(1+c)*e)/(2*D);Vp=sig*(1-e)/(2*D)
    om=a/K
    check(Cp-K/(R**2+a**2))
    check(Ep-(1-2*M/(M+d+s.I*a)))
    check(Vp-(Q*(M+d)/K-s.I*om*Q))
    check((Ep-Ep.subs(a,-a))/(2*s.I)-2*M*om)
    check(d+2*om*M*a+Q**2*(M+d)/K-M)
    print('Charged endpoint normalization PASS')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep assertions enabled.')
    for e in [-1,1]:verify(e)
    modes();charge()


