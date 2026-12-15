"""Exact on-shell checks of the transverse legs before taking any residue.
All derivatives of an angular scalar reduce to H,J=S H'. No physical integer
value is assigned to the azimuth or either angular separation constant.
"""
from itertools import combinations, combinations_with_replacement, product
import flint
import gravity_density as g
import maxwell_density as e
if not __debug__:
    raise RuntimeError("Run without -O.")
flint.ctx.threads = 1


def differentiated(get,k,d,h,L,m):
    """Coefficient of radial derivative d, angular basis index h, in d_k."""
    if k == 0:
        return g.Z
    f = get(d,h)
    if k == 1:
        return f.dr()+(get(d-1,h) if d else g.Z)
    if k == 2:
        return f.dy()+get(d,1-h)*(1/g.s if h else m*m/g.s-L)
    return m*f


def check_gravity(sign,magnetic):
    # mixed() checks the trace of each raw tensor and of its connection.
    mixed = g.mixed(sign,magnetic)
    L,m = g.F(g.LA if sign>0 else g.LB),sign*g.m
    D,p = g.Dlt,g.u*m
    def radial(initial):
        # Reductions of Delta^3 U^(d) on the gravity ODE, d=0..4.
        A,B = initial
        C = (L-2)*A+(D.dr()-2*p)*B
        T = L*D*B-2*p*C
        return (D**3*A, D**3*B, D**2*C, D*T, L*D*C-(D.dr()+2*p)*T)
    def conn(d,h,k,i,j):
        if d>3:
            return g.Z
        return mixed[d,h][1][k][i][j]
    for i,j in combinations_with_replacement(g.ix,2):
        for h in (0,1):
            # delta Ric_ij = nabla_k gamma^k_ij, since gamma^k_ik = 0.
            terms = []
            for d in range(5):
                v = sum(differentiated(lambda n,z:conn(n,z,k,i,j),k,d,h,L,m)
                        for k in g.ix)
                for k,b in product(g.ix,repeat=2):
                    v += (g.gb[k][k][b]*conn(d,h,b,i,j)
                          -g.gb[b][k][i]*conn(d,h,k,b,j)
                          -g.gb[b][k][j]*conn(d,h,k,i,b))
                terms.append(v.norm())
            for initial in ((g.O,g.Z),(g.Z,g.O)):
                assert not sum(z*w for z,w in zip(terms,radial(initial))),(sign,magnetic,i,j,h)
    if sign>0:
        for d,h in product(range(3),range(2)):
            x = g.mul(g.mul(g.gi,g.high(sign,d,magnetic)[h]),g.gi)
            v = e.grav(e.la,e.m0,h,d,par=magnetic)
            assert all(not (x[i][j]+v[i][j]) for i,j in product(g.ix,repeat=2))
    print("gravity",sign,magnetic,"all 10 Ricci components and traces zero")


def check_maxwell(sign,magnetic):
    L,m = (e.la if sign>0 else e.lb),sign*e.m0
    lower = {(d,h):e.em(L,m,h,d,par=magnetic) for d,h in product(range(3),range(2))}
    density = {(d,h):e.compact(e.mat(lambda i,j:
                 e.Sig*sum(e.gi[i][p]*v[p][q]*e.gi[q][j]
                           for p,q in product(e.ix,repeat=2))))
               for (d,h),v in lower.items()}
    D,p = g.Dlt,g.u*m
    for h in (0,1):
        terms = []
        for d in range(4):
            def partial(tab,i,j,k):
                def get(n,z):
                    return tab[n,z][i][j] if n<=2 else g.Z
                return differentiated(get,k,d,h,L,m)
            for i,j,k in combinations(g.ix,3):
                assert not (partial(lower,i,j,k)+partial(lower,j,k,i)+partial(lower,k,i,j))
            terms.append([sum(partial(density,i,j,i) for i in g.ix).norm() for j in g.ix])
        for A,B in ((g.O,g.Z),(g.Z,g.O)):
            C = L*A-2*p*B
            weight = (D**2*A,D**2*B,D*C,L*D*B-(D.dr()+2*p)*C)
            for j in g.ix:
                assert not sum(terms[d][j]*weight[d] for d in range(4)),(sign,magnetic,h,j)
    print("Maxwell",sign,magnetic,"closure and all four divergence components zero")


if __name__=="__main__":
    for helicity in ((1,0),(1,1),(-1,0)):
        check_gravity(*helicity)
    for helicity in product((1,-1),(0,1)):
        check_maxwell(*helicity)
    print("PASS on-shell identities for the input tensors")
