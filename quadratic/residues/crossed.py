"""Optional crossed-vertex check with both transverse helicity differences.

Run directly beside direct.py and maxwell_density.py. The raw density is
generated in memory. The certificate needs no new coefficients. On the
positive pole the magnetic-gravity combination has the opposite primitive
to the electric-gravity combination at fixed Maxwell helicity.
"""
from itertools import product
from math import factorial
import direct as d
import maxwell_density as fields


def crossed(remove_B):
    pairs = list(product(range(2),range(3)))
    anchor = fields.normalized(0,remove_B)
    right = {ij:fields.em(fields.lb,-fields.m0,*ij,par=1) for ij in pairs}
    left = {}
    for ij in pairs:
        h = fields.grav(fields.la,fields.m0,*ij,par=1)
        left[ij] = fields.compact(fields.mul(fields.mul(h,anchor),fields.gi))
    residue = [d.zero]*16
    for (h,i),A in left.items():
        for (l,j),B in right.items():
            w = (-4*fields.Sig*sum(A[x][z]*B[z][x] for x in fields.ix for z in fields.ix)).norm()
            if not w:
                continue
            assert w.a == w.b and -w.a in (0,1,3) and not w.c % 2
            n,k = -w.a,w.c//2
            # For a triple pole the Taylor weights are the first three
            # coefficients of (1+2v)^degree / (1+v)^3.
            for q in range(n):
                acc = {}
                for (r,u,y,a,b,m),coeff in w.p.terms():
                    assert not (y+h+l) % 2
                    weight = (1,2*r-3,2*r*(r-1)-6*r+6)[q]
                    key = (u+r,y+r,a,b,m)
                    acc[key] = acc.get(key,0) + weight*coeff
                vec = [d.zero]*4
                vec[2*h+l] = d.C.from_dict(acc)
                p = n-q-1
                d.add_product(residue,vec,i,j+1,p,11-n-q,11-n-q,2+k,5,
                              d.Q(1,2**(n+q)*factorial(p)))
    return residue


def verify():
    coefficients = d.read(d.DATA/"direct_coeffs.json")
    for tag in ("raw","nob"):
        def column(suffix):
            return [d.C.from_dict({tuple(k):d.Q(v) for k,v in col})
                    for col in coefficients[tag+suffix]]
        assert column("_Gb") == [-v for v in column("")]
        F = [-v for v in column("_Eb")]
        assert d.derivative(tag,F) == crossed(int(tag == "nob"))
        assert d.endpoints(tag,F) == 8
        print(tag, "both transverse helicity differences, 16 exact identities and 8 endpoint checks")
    print("PASS 32 additional direct identities, 16 endpoint divisibilities")


if __name__ == "__main__":
    verify()
