"""Generate data/direct_coeffs.json from the transferred primitives.

This optional provenance step restores the exact derivatives previously
removed by angular integration by parts. Verification in direct.py does
not read any of these transferred primitives and does not require this script.
"""
from direct import (DATA,C,Q,K,S,D,u,y,zero,read,cases,denominator,
                    pole_terms,angular,add_product,verify)
from math import factorial
import json


def generate(name,folder,parity):
    # Multiply the full primitive by this single polynomial.
    scale = K*u**11*y**10*S**6*D**4
    A = [zero]*16
    for (i,j,n,t,k,q),vec in pole_terms(name,folder,parity).items():
        h = n-q
        for e in range(h-1):
            add_product(A,vec,i,j,h-2-e,10-t-q-e,10-t-q-e,6+k-e,4,
                        Q((-1)**e,2**(t+q)*factorial(h-1)))
            vec = [S*y*v.derivative(1)-((t+q+e)*S+2*(k-e)*y*y)*v+y*w
                   for v,w in zip(vec,angular(vec))]
    if name.startswith("gravity_"):
        old = read(folder/("odd.json" if parity else "even.json"))
        for g,terms in enumerate(old):
            v = C.from_dict({tuple(k[1:]):Q(x) for k,x in terms})
            A[g] += v*K*u**8*S**2*y**7*D**4
    else:
        from direct import b
        old = read(folder/"primitive.json")[name]
        multiplier = K*u**11*S**5 if name.startswith("direct") else (b-2)*u**10*S**4
        for g,terms in enumerate(old):
            v = C.from_dict({(ux,yx,la,lb,mx):Q(x) for (la,lb,mx,ux,yx),x in terms})
            A[g] += v*multiplier*y**10*D**4
    common,rem = divmod(scale,denominator(name))
    assert not rem
    out = []
    for v in A:
        p,rem = divmod(v,common)
        assert not rem
        out.append([[list(map(int,k)),str(c)] for k,c in p.terms()])
    return out


if __name__ == "__main__":
    if (DATA/"direct_coeffs.json").exists():
        raise SystemExit("Run check.py --full to preserve the supplied coefficients.")
    table = {name:generate(name,folder,parity) for name,folder,parity in cases()}
    (DATA/"direct_coeffs.json").write_text(json.dumps(table,separators=(",",":")),encoding="ascii")
    verify()
