"""Exact direct check of both moving poles in the stationary cubic density.

Use Python 3.12 and python-flint 0.9. The only inputs are the three raw tensor
densities and data/direct_coeffs.json. No angular integration by parts, fits,
stored radial solutions, or numerical choices of ell, m or spin are used.
All 16 tensor components use the order (H1,J1) x (H2,J2) x (P1,P1') x (P2,P2').
The coefficient ring uses a,b for lambda_1,lambda_2 and u=i times Kerr spin.
"""
from collections import defaultdict
from functools import lru_cache
from itertools import product
from math import factorial, comb
from pathlib import Path
import json
import flint

if not __debug__:
    raise RuntimeError("Run without -O to retain all exact checks.")
flint.ctx.threads = 1
DATA = Path(__file__).resolve().parent / "data"
Q = flint.fmpq
C = flint.fmpq_mpoly_ctx.get(["u", "y", "a", "b", "m"])
u, y, a, b, m = C.gens()
S = 1 - y*y
delta = -u*S - 2*y
D = u*delta                            # Delta(u y)
dr_D = 2*(u*y - 1)                    # partial_r Delta at r=u y
one, zero = C.constant(1), C.constant(0)
K = (a-2)*(b-2)                       # temporary radial clearing factor
COMMON = S*y**3*D**2
EM = ("direct","raw","nob","direct_Eb","raw_Eb","nob_Eb","raw_Gb","nob_Gb")


def read(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def cases():
    for pol in ("electric","magnetic"):
        for parity in (0,1):
            yield f"gravity_{pol}_{parity}", DATA/"gravity"/pol, parity
    for name in EM:
        yield name, DATA/"maxwell", int("_" in name)


def denominator(name):
    if name.startswith("gravity_"):
        return COMMON
    return delta if name.startswith("direct") else delta**2


def angular(v):
    """Transpose of the sum of the two leg transport matrices, times S."""
    r,t,f,j = v
    A,B = m*m-a*S,m*m-b*S
    return [B*t+A*f, r+A*j, r+B*j, t+f]


@lru_cache(None)
def radial(leg,n):
    """(lambda-2) D^max(n-2,0) U^(n) in the basis (P=U',P').

    For a Maxwell leg use n=i+1. Its artificial lambda-2 divides each
    coefficient identically and is canceled before any specialization.
    """
    L = (a,b)[leg]
    p = (-1)**leg*u*m
    if n == 0:
        return [2*p-dr_D,D]
    if n == 1:
        return [L-2,zero]
    if n == 2:
        return [zero,L-2]
    k = n-2
    return [(L-(k-1)*(k-2))*(D if k>1 else one)*x - ((k-1)*dr_D+2*p)*w
            for x,w in zip(radial(leg,n-2),radial(leg,n-1))]


def rows(name,folder):
    data = read(folder/"density.json")
    if name.startswith("gravity_"):
        yield from data
    else:
        for h,l,i,j,n,k,entries in data[name]:
            yield i+int(name.startswith("direct")),j+1,2*h+l,-n,-n,k,entries


def pole_terms(name,folder,parity):
    """Expand the original density at its two poles using the binomial theorem.

    Average the integrand with its equatorial reflection. For the reflected
    term the pole orders exchange and the numerator receives the parity sign.
    In either term store the z^q coefficient of r^deg/(r+uy)^t at r=uy+z,
    after removing z^-n and multiplying by (2uy)^(t+q).
    """
    pool = defaultdict(dict)
    for i,j,g,aa,bb,k,entries in rows(name,folder):
        assert aa <= 0 and bb <= 0
        for (deg,ux,yx,la,lb,mx),value in entries:
            sign = (-1)**(yx+g//2+g%2+parity)
            key = (ux+deg,yx+deg,la,lb,mx)
            for n,t,w in ((-aa,-bb,1),(-bb,-aa,sign)):
                if n == 0:
                    continue
                group = pool[i,j,g,n,t,k,deg]
                group[key] = group.get(key,0)+Q(value)*Q(w,2)
    result = defaultdict(lambda: [zero]*4)
    for (i,j,g,n,t,k,deg),terms in pool.items():
        pol = C.from_dict(terms)
        for q in range(n):
            # [z^q] (1+2z)^deg (1+z)^(-t)
            weight = sum(comb(deg,v)*2**v*(-1)**(q-v)*
                         (comb(t+q-v-1,q-v) if t else int(q==v))
                         for v in range(min(deg,q)+1))
            result[i,j,n,t,k,q][g] += weight*pol
    return result


def add_product(out,vec,i,j,p,pu,py,ps,pd,c):
    """Multiply by the p-th r derivative of U1^(i) U2^(j)."""
    for h in range(p+1):
        I,J = i+h,j+p-h
        e = pd-max(0,I-2)-max(0,J-2)
        assert min(pu,py,ps,e) >= 0
        factor = u**pu*y**py*S**ps*D**e*(c*comb(p,h))
        for l,r in product(range(2),repeat=2):
            w = factor*radial(0,I)[l]*radial(1,J)[r]
            for g,v in enumerate(vec):
                out[4*g+2*l+r] += w*v


def residue(name,folder,parity):
    """Original positive-pole residue times K u^11 y^11 S^2 D^5."""
    out = [zero]*16
    for (i,j,n,t,k,q),vec in pole_terms(name,folder,parity).items():
        p = n-q-1
        add_product(out,vec,i,j,p,11-t-q,11-t-q,2+k,5,Q(1,2**(t+q)*factorial(p)))
    return out


def derivative(name,F):
    """Differentiate F^T V / denominator(name), with the same scale as residue()."""
    scaled = [v*(COMMON//denominator(name)) for v in F]
    ans = [zero]*16
    for g,v in enumerate(scaled):
        ans[g] += S*y*D*v.derivative(1) + ((2*y*y-3*S)*D-2*S*y*D.derivative(1))*v
        for axis,(L,offset) in enumerate(((a,8),(b,4),(a,2),(b,1))):
            bit = bool(g & offset)
            if axis < 2:
                ans[g^offset] += y*D*(m*m-L*S if bit else one)*v
            else:
                ans[g^offset] += u*S*y*(L if bit else D)*v
                if bit:
                    ans[g] -= u*S*y*(2*(-1)**axis*u*m)*v
    return [v*K*u**11*y**7*D**2 for v in ans]


def endpoints(name,F):
    """Each primitive is O(S^(|m|-q)); check exceptional cases |m| <= q."""
    q = int(name.startswith("gravity_"))
    count = 0
    for ep in (-1,1):
        for mv in range(-q,q+1):
            h = abs(mv)
            def vector(L):
                H = term = one
                for k in range(q-h):
                    term = term*(y-ep)*(L-(h+k)*(h+k+1))*Q(1,2*ep*(h+k+1)*(k+1))
                    H += term
                return [H,S*H.derivative(1)-h*y*H]
            va,vb = vector(a),vector(b)
            for ij in range(4):
                v = sum((w*z*F[4*g+ij] for g,(w,z) in enumerate(product(va,vb))),zero)
                assert not v.subs({"m":mv}) % (y-ep)**(1+q-h), (name,ep,mv,ij)
                count += 1
    return count


def verify():
    raw = read(DATA/"direct_coeffs.json")
    assert set(raw) == {name for name,_,_ in cases()}
    checks = 0
    for name,folder,parity in cases():
        entries = raw[name]
        assert len(entries) == 16
        F = [C.from_dict({tuple(k):Q(v) for k,v in col}) for col in entries]
        rhs = residue(name,folder,parity)
        lhs = derivative(name,F)
        assert rhs == lhs, (name,[len(x-y) for x,y in zip(rhs,lhs)])
        checks += endpoints(name,F)
        print(name,"16 identities, degree in y",max(v.degrees()[1] for v in F),
              "terms",sum(len(v) for v in F))
    print("PASS",16*len(raw),"direct polynomial identities,",checks,"endpoint divisibilities")


if __name__ == "__main__":
    verify()
