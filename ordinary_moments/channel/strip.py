from pathlib import Path
import json
import sympy as sp
here=Path(__file__).resolve().parent
u,q,w,t,z=sp.symbols("u q w t z")
b2=1-q**2
def read(label,k,seedbasis=True):
    d=json.loads((here/f"independent_{label}_fixed.json").read_text())
    mat=sp.zeros(2,2)
    for tag,r in d.items():
        for i,o in enumerate(r['raw'][str(k)]):
            mat[i,int(tag[-1]=='V')]+=t**tag[:2].count('V')*sum(sp.Rational(c)*u**a*q**n for a,n,c in o)
    if seedbasis:
        boost=sp.Matrix([[1,q],[q,1]])
        mat=(boost.inv()*mat*boost)*(1+q*w)**2
        mat=mat.applyfunc(lambda v:sp.factor(v.subs(t,(w+q)/(1+q*w))))
    return mat
