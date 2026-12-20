"""Second derivation of the 53 map using the released degree-projection recurrence.
Compute spin-polynomial growth at level 2 and check decay at level 13. No target imported.
"""
import os,sys,json,time
from pathlib import Path
from itertools import product
here=Path(__file__).resolve().parent
os.environ['DEPTH']='13'
sys.path.insert(0,str(here/'series'))
import solids as f
def run(key):
    legs=tuple((l,m,'E' if j=='G' else 'V') for l,m,j in zip((2,2,3),(2,2,-1) if key[0]=='A' else (0,2,1),key[1:]))
    h=f.solution(legs,incoming=f.solid)
    ln=f.logpart(h)
    f.verify(f.field_eq(dict(f.ebg),1,ln,7,3),('log',legs))
    typ='EV'[key.count('V')%2]
    out=[]
    for c,s in product((-1,1),repeat=2):
        v=f.project_all(ln,7,5,3,typ,c,s)
        f.test_ode(v,7,5,3,typ,s)
        ref=f.project_all(f.org(5,3,typ),5,5,3,typ,c,s)
        assert not ref.at(0)-f.one
        a=v.at(2)
        w=v-f.z**2*a*ref
        assert not any(w.at(i) for i in range(13))
        assert not w.at(13)+2*f.K(5,3,2 if typ=='E' else 1)*a
        if key[0]=='A' and key[1]==key[2]: a=a/2
        assert not a.b and all(not any(p) for p,val in a.p.terms())
        out.append(str(a))
    assert len(set(out))==1
    return out[0]
if __name__=='__main__':
    tar=here/'separated.json'
    output={}
    for group in 'AB':
        for modes in product('GV',repeat=3):
            if group=='A' and modes[:2]==('V','G'):continue
            key=group+''.join(modes)
            start=time.perf_counter()
            output[key]=run(key)
            print(key,output[key],round(time.perf_counter()-start,2),flush=True)
    assert len(output)==14
    tar.write_text(json.dumps(output,indent=1)+'\n',encoding='utf8')
