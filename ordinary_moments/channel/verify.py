"""Compare the raw metric calculation, polar separation and two-orientation identity.
Input parameters M=1; real charge |q|<1, w=(t-q)/(1-qt) with |t|<=1.
"""
from strip import *
N=sp.Matrix([[303*w*w-784,-260*w],[143*w,68*(2*w*w-15)]])
R5=N*sp.Rational(4,2145)
ref=json.loads((here/'separated.json').read_text())
assert ref == json.loads((here/"expected.json").read_text())
def norm(P):
    return P.applyfunc(sp.factor)
n=0
def check(zero):
    global n
    assert not any(norm(zero))
    n+=1
for j,label in enumerate('AB'):
    m=read(label,5)
    v=sp.zeros(2)
    for key,entry in ref.items():
        if key[0]!=label:continue
        v[key.count('V')%2,int(key[-1]=='V')]+=sp.Rational(entry)*w**key[1:3].count('V')
    check(v-(-2,-sp.Rational(3,2))[j]*R5)
    check(m-b2**2*v)
A,B=[read(v,5) for v in 'AB']
check(A-2*B-b2**2*R5);check(-A-2*B-5*b2**2*R5)
assert sp.factor(N.det())==24*(17*w**2-56)*(101*w**2-595) or sp.expand(N.det()-24*(17*w**2-56)*(101*w**2-595))==0
assert 303+260<784 and 143+136<68*15
# Direct inverse boost of the physical vector. No cancellation by charge norm in C.
def h(l,j=2):
    f=sp.factorial
    return (-1)**j*4**l*f(l+j)*f(l-j)*f(l)**2/f(2*l+1)/f(2*l)
J=sp.Matrix([[1,q],[q,1]])
D=sp.diag(h(5),h(5,1))
assert sp.factor((J*D*R5*J.inv()).det()-D.det()*R5.det())==0
# Neutral, mixed coefficients divided by E^2 * M^{l+8} * (input real or i imaginary).
for l in (3,5):print('h',l,h(l))
Y=sp.symbols('Y')
c3=sp.Rational(128,4455)*h(3)*sp.Rational(9,64)
c5=R5[0,0].subs(w,0)*h(5)*sp.Rational(9,64)
print('C33',c3,'C53',c5,'(multiply T_l and the orientation vectors)')
print('det N',sp.factor(N.det()))
print(n*4,'exact entries agree in all 14 terms; two charge outputs. The degree-five matrix is nonsingular in the stated domain.')
assert c3==sp.Rational(16,51975)
assert len(ref)==14
