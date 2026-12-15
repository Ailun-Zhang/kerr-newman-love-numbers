"""Full symbolic GG concomitant for arbitrary λA,λB,m. Separate parity contractions."""
from gravity_transport import *


def lag(z, k, ls):
    return math.prod((z - l for l in ls if k != l)) / math.prod((k - l for l in ls if k != l))


def dense(s, n):
    return [sum((s[j * (n + 1) + k] * Y ** k for k in range(n + 1))) for j in range(16)]


def find(folder, par, n=17):
    arr = generate(folder / 'density.json', par, n)
    # Avoid resonances of the trial ansatz and rank jumps at integral angular degrees.
    ls = range(137, 141)
    rs = range(233, 237)
    ms = range(5, 13)
    us = range(2, 9)

    def combo(seq, xx, fn):
        v = [C.constant(0)] * 16
        for i in seq:
            z = lag(xx, i, seq)
            v = [a + b * z for a, b in zip(v, fn(i))]
        return v

    def left(l):
        print('  parity', par, 'interpolation node', l, flush=True)
        return combo(rs, LB, lambda r: combo(ms, MW, lambda m: combo(us, U, lambda u: dense(solve(arr, l, r, m, u), n))))
    out = combo(ls, LA, left)
    (folder / ('even.json' if par == 0 else 'odd.json')).write_text(json.dumps([[[list(map(int, k)), str(v)] for k, v in p.terms()] for p in out], separators=(',', ':')))


def verify(folder, par):
    raw = json.loads((folder / ('even.json' if par == 0 else 'odd.json')).read_text(encoding='utf8'))
    phi = [C.from_dict({tuple(k): fmpq(v) for k, v in z}) for z in raw]
    body, (e, a, b, gl, g) = angular_matrix(folder / 'density.json', par)
    assert (e, a, b, gl) == (-5, -1, -4, 1) and g == (LA - 2) * (LB - 2)
    res = [i - j for i, j in zip(differential(phi, 1, 0), body)]
    assert len(phi) == len(body) == 16
    assert not any(res)
    return phi
