"""Obtain both output coefficients from measured fields, before comparing with the static input."""

from fields import Q, addmat, full_field, scaleg
from charging import Physical, make, lk, empty
from physical import solve_physical, take, observed, restored


def as_vector(v):
    return [str(Q(x)) for x in v]


def response_polynomial(p):
    """Dense rational coefficients in u=i a, with explicit zeros for all 16 grades."""
    coeff = [Q(0)] * 16
    for (r, z, w, n), value in p.terms():
        assert r == z == w == 0 and n <= 15
        coeff[n] = value
    return list(map(str, coeff))


def experiment(M, charge, b, v, w, upper_only=False):
    """Keep the spin indeterminate. Only incident fields and the linear reference are charged."""
    record = dict(M=M, Q=charge, b=b, v=as_vector(v), w=as_vector(w))
    M, charge, b = map(Q, (M, charge, b))
    N = 2 if upper_only else 15
    system = Physical(M, charge, b, [(2, 2), (4, 2)], N)
    for index, (degree, vec) in enumerate(((2, v), (4, w))):
        G, E = map(Q, vec)
        incoming = make(M, charge, b, degree, 2, G, E, N)
        for n in range(N + 1):
            R, J = full_field(system, (n, 1 - index, index), incoming.g[lk(n)], incoming.em[lk(n)])
            assert empty(R) and not any(J)
    for n in range(N + 1):
        for k in ((n, 2, 0), (n, 1, 1), (n, 2, 1)):
            solve_physical(system, k)
        if n < 2:
            metric, field = take(system, n)
            assert empty(metric) and empty(field), ("higher applied log", n)
    measured = observed(*take(system, 2), 6)
    assert all(h.is_constant() for h in measured)
    A, B = (p[0, 0, 0, 0] for p in measured)
    record["alpha"] = as_vector((A, B))
    if upper_only:
        return record
    reference = restored(make(M, charge, b, 6, 6, A, B, N - 2))
    for n in range(2, N + 1):
        metric, field = take(system, n)
        ref_g, ref_f = reference[n - 2]
        metric = addmat(metric, scaleg(ref_g, -1))
        field = addmat(field, scaleg(ref_f, -1))
        if n < N:
            assert empty(metric) and empty(field), ("unsubtracted tensor", n)
    record["beta"] = [response_polynomial(p) for p in observed(metric, field, -7)]
    return record


def positive_cases():
    """The first three charges straddle both pure-Maxwell reversals."""
    electric = (0, 1)
    for M, Qc, b in ((25, 7, 24), (37, 12, 35), (13, 5, 12), (5, 3, 4)):
        yield experiment(M, Qc, b, electric, electric)
    yield experiment(37, 12, 35, (1, 0), (1, 0))
    yield experiment(5, 3, 4, (1, "3/5"), (1, "3/5"))
    yield experiment(5, 3, 4, (1, -2), (3, 1))
