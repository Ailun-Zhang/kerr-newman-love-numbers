"""Finite ring formulae from the metric and first-order gauge/calibration tests."""
from ring_readout import *
from frequency_ring import compute
import json
def rpoint(kw):
    rows=ring_values(getmetric(**kw))
    va,vb,vc=(item[0] for item in rows)
    c0,c1,c2=(item[1] for item in rows)
    intensity0=sy.factor(-sy.Rational(3,8)*va*c0)
    intensity2=sy.factor(sy.Rational(3,8)*(va*c2+vc*c0-vb*c1))
    weighted0,weighted2=[sy.factor(item*(1-2/x)**2) for item in response(rows)]
    unit0=sy.factor(va*va/4)
    unit2=sy.factor((vb*vb-2*va*vc)/4)
    assert sy.cancel(unit0-(1-2/x)**2)==0
    assert sy.cancel(intensity0-weighted0)==0
    assert sy.cancel(intensity2-weighted2-unit2*intensity0/unit0)==0
    return dict(base0=unit0,base2=unit2,intensity0=intensity0,intensity2=intensity2,weighted2=weighted2)
def runchecks():
    records={}
    for label,alpha in [('static',0),('half',Q(2,3)),('compensated',Q(4,3))]:
        settings=dict(alpha=alpha)
        raw=rpoint(settings)
        val={k:sy.factor(coeff(v)) for k,v in raw.items()}
        assert not any(val[k] for k in ('base0','base2','intensity0'))
        assert not sy.expand(val['intensity2']-val['weighted2']+sy.Rational(1048,27))
        print('coefficients',label,val,flush=True)
        records[label]=raw
    with contextlib.redirect_stdout(io.StringIO()):
        v=compute()
    freq=coeff(v)
    assert sy.expand(freq+sy.Rational(752,225)+sy.Rational(64,15)*h)==0
    records['frequency']={'intensity1':v}
    print('frequency',freq,flush=True)
    fs=records['static'];fc=records['compensated']
    for k in ('intensity2','weighted2'):
        assert sy.cancel(fc[k]-fs[k]-4*v)==0,(k,sy.factor(fc[k]-fs[k]-4*v))
        assert sy.cancel(fc[k]+fs[k]-2*records['half'][k])==0
    assert coeff(fc['intensity2'])==-sy.Rational(5224,135)
    assert coeff(fc['weighted2'])==sy.Rational(16,135)
    assert sy.expand(coeff(fs['intensity2'])-sy.Rational(256,15)*h+sy.Rational(17096,675))==0
    print('complete radial functions obey the affine frame identity',flush=True)
    for lab,kw in setup_cases()[3:]:
        for label,alpha in [('static',0),('compensated',Q(4,3))]:
            trial=rpoint(dict(alpha=alpha,**kw))
            for k in ('intensity2','weighted2'):
                assert not sy.expand(coeff(trial[k])-coeff(records[label][k])),(lab,label,k)
        print('nuisance',lab,'pass in both frames',flush=True)

    from pathlib import Path
    reference=json.loads((Path(__file__).resolve().parents[1]/'data'/'ring_fields.json').read_text())
    for name,row in records.items():
        for k,val in row.items():
            want=sy.sympify(reference[name][k],locals={'r':x,'H':h,'P':pd})
            assert sy.cancel(val-want)==0,(name,k)
    print('All complete radial fields agree with the archived expressions.')
if __name__=='__main__':runchecks()
