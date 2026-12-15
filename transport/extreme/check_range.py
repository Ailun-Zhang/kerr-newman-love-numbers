"""Exact finite rank tests for Lemma 2 in EXTREME.md. Standard library only.

A solid harmonic is represented in variables u=x+iy, v=x-iy and z.
The vectors of spherical weights -1,0,+1 act as 2 d_u, d_z and 2 d_v.
The full representation is tested, including the low-weight exceptions.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement

DIRECTIONS = (-1, 0, 1)


def add(out, key, value):
    out[key] = out.get(key, Q(0)) + value
    if out[key] == 0:
        del out[key]


@lru_cache(None)
def solid(degree, weight):
    p = {}
    val = Q(1)
    for j in range((degree - abs(weight)) // 2 + 1):
        a, b, d = max(weight, 0) + j, max(-weight, 0) + j, degree - abs(weight) - 2 * j
        p[(a, b, d)] = val
        val = -val * Q(d * (d - 1), 4 * (a + 1) * (b + 1))
    return p


@lru_cache(None)
def derivative(k, w, e):
    """Return the coefficient on the new solid harmonic after radial factors are stripped."""
    degree = k if k >= 0 else -k-1
    if abs(w) > degree:
        return Q(0)
    target = k-1 if k >= 1 else -k
    u = {}
    for (a, b, d), val in solid(degree, w).items():
        t = [a,b,d]
        slot = {-1:0, 0:2, 1:1}[e]
        if t[slot]:
            coef = (1 if not e else 2) * t[slot] * val
            t[slot] -= 1
            if k >= 0:
                add(u,tuple(t),coef)
            else:
                for off in [(1,1,0),(0,0,2)]:
                    add(u, tuple(i+j for i,j in zip(t,off)),coef)
        if k < 0:
            off = {-1:(0,1,0),0:(0,0,1),1:(1,0,0)}[e]
            add(u, tuple(i+j for i,j in zip((a,b,d),off)),-(2*degree+1)*val)
    if not u:
        return Q(0)
    other = solid(target,w+e)
    first = next(iter(other))
    ratio = u[first] / other[first]
    assert u == {key:ratio*value for key,value in other.items()}
    return ratio


def rank(matrix):
    matrix = [row.copy() for row in matrix]
    if not matrix:
        return 0
    found = 0
    for j in range(len(matrix[0])):
        pivot = next((i for i in range(found,len(matrix)) if matrix[i][j]),None)
        if pivot is None:
            continue
        matrix[found], matrix[pivot] = matrix[pivot], matrix[found]
        for i in range(found+1,len(matrix)):
            ratio = matrix[i][j]/matrix[found][j]
            matrix[i] = [a-ratio*b for a,b in zip(matrix[i],matrix[found])]
        found += 1
    return found


def defects(k,m):
    degree = k if k >= 0 else -k-1
    target = k-1 if k >= 1 else -k
    scal = [derivative(k,m-e,e) for e in DIRECTIONS if abs(m-e) <= degree]
    scal_def = int(abs(m) <= target) - int(any(scal))
    output = [e for e in DIRECTIONS if abs(m-e) <= target]
    cols = [(a,b) for a,b in combinations_with_replacement(DIRECTIONS,2)
            if abs(m-a-b) <= degree]
    def entry(e,a,b):
        return ((derivative(k,m-a-b,a) if b==e else Q(0))
              + (derivative(k,m-a-b,b) if a==e else Q(0)))
    vect = [[entry(e,a,b) for a,b in cols] for e in output]
    return scal_def, len(output)-rank(vect)


if __name__ == "__main__":
    count = 0
    failures = []
    for k in range(-26,26):
        for m in range(-abs(k)-3,abs(k)+4):
            ds,dv = defects(k,m)
            if ds or dv:
                failures.append((k,m,ds,dv))
            assert ds == int(k==0 and m==0)
            assert dv == int(k in (-1,0) and abs(m)<=1)
            count += 1
    print("PASS",count,"pairs (k,m). Only low-weight defects follow.")
    print("Columns k, m, scalar defect, vector defect.")
    for item in failures:
        print(*item)
