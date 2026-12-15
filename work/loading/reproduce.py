"""Recompute all signed tests using the adjacent exact orbit series."""
import sys
from functools import lru_cache
from pathlib import Path
from itertools import product

if not __debug__:
    raise RuntimeError("Enable Python assertions")
sys.dont_write_bytecode = True
import sympy as sp
from loading import z, t, polynomials

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'flow'))
import crossings as c

assert c.D == 12
driver = c.incidence(c.Q(1), c.Q(0))
LEGS = ((2, 2), (2, 2), (6, 2), (6, -6))


@lru_cache(None)
def solve(test, triple):
    """The paired result is beta_i. Extract P_i by setting u^2=-z and dividing by u."""
    raw = c.paired((test,) + triple, driver)
    assert raw.b == 0
    ans = sp.Rational(0)
    for (iz, iy, n, ilog), coef in raw.p.terms():
        assert iz == iy == ilog == 0 and n % 2 == 1
        ans += sp.Rational(str(coef))*(-z)**((int(n)-1)//2)
    return ans


def main():
    # The seed is invariant under F -> -F. Only words with an even number of
    # electromagnetic entries are needed. E here denotes a mass column.
    words = {}
    for species in product('EV', repeat=4):
        if species.count('V') % 2:
            continue
        legs = tuple((l, m, k) for (l, m), k in zip(LEGS, species))
        cols = tuple(solve(legs[i], tuple(sorted(legs[:i]+legs[i+1:]))) for i in range(4))
        assert not sp.expand(sum(cols))
        words[species] = cols
        print('PASS signed sum', ''.join(species), flush=True)
    assert len(words) == 8
    for kind in ('G', 'V'):
        test = 'E' if kind == 'G' else 'V'
        first, third, fourth, _, _ = polynomials(kind)
        for i, target in enumerate((first, first, third, fourth)):
            actual = 0
            # With the common boost removed every mass slot contributes
            # (1,-q), while an electric test contributes (-q,1).
            for word, cols in words.items():
                n = word[:3].count('V') + int(word[3] != test)
                assert n % 2 == int(kind == 'V')
                actual += cols[i]*t**(n//2)
            assert not sp.expand(actual-target), (kind, i+1, actual-target)
            print('PASS exact spin and charge polynomial', kind, 'slot', i+1)
    print('PASS all four 2266 tests in both physical channels,', solve.cache_info().misses,
          'independent seed solves')


if __name__ == '__main__':
    main()
