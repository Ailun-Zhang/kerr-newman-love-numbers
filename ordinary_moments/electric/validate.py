"""Predict the measured regular moments after the field calculation is complete."""
from pathlib import Path
import json
from fractions import Fraction as F
import sympy as s
import sys
root=Path(__file__).resolve().parent
def read(name):return json.loads((root/name).read_text())
def verify(data,bypass=False):
    A,B,q=[s.Rational(data[k])for k in ('A','B','q')]
    if bypass:q=0
    # Use the physical charge label only to impose the matching completion, before forward boost.
    u,t,h=s.symbols("u t h")
    z=-u**2
    F=A**3*(5880+203910*z+(160875*q**2-156240)*z**2)+q*z*(2600-66170*z)*A*A*B+(1920+13892*z-62927*z**2)*A*B**2
    L=q*z*(5265*z-1300)*A**3+(960+33856*z+(32175*q**2-24216)*z**2)*A*A*B+2080*q*z**2*A*B**2+(288+100*z-4553*z**2)*B**3
    t3=(1-8*u**2)*(1-s.Rational(5,4)*u**2)*(1+u*u/2-u**4/8-18*t*(u**2-u**4/2)-162*h*u**4)
    val=32*s.Rational(8,105)/16891875
    ans={}
    for field,p in zip('ge',(F,-2*L)):
        target=s.expand(val*t3*p)
        expected=s.Add(*(target.coeff(u,j)*u**j for j in (0,2,4)))
        actual=sum(s.Rational(v)*u**j*{0:1,3:t,5:h}[idx]for j,idx,v in data[field]['even'])
        diff=s.expand(actual-expected)
        ans[field]=str(diff)
    return ans
def verify_name(name):
    data=read(name)
    diff=verify(data);omitted=verify(data,True)
    print(name,'diff',diff,'omit D',str(omitted)[:84],flush=True)
    if data['comp']=='1':assert all(k=='0'for k in diff.values()),diff
    else:
        assert not all(k=='0' for k in diff.values()),diff
        assert all(k=='0'for k in omitted.values()),omitted
    return {'name':name,**{k:data[k]for k in ('A','B','q','comp')},'residual':diff,'vs_zero_compensator':omitted}
if __name__=="__main__":
    names=sorted(p.name for p in root.glob("*result_4_full.json"))
    assert len(names)==9
    report=[verify_name(n) for n in names]
    assert sum(t["comp"]=="1" for t in report)==8
    assert sum(t["comp"]=="0" for t in report)==1
    (root/"verified.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
