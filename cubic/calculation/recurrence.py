"""Independent rational readback of the two master recursions. Standard library only."""

from fractions import Fraction as Q
from reference import read, H6, DATA, neutral, static_table


def rows(a):
    return [{int(k): Q(v) for k, v in h.items()} for h in a]


def at(A, j, n):
    return A[j].get(n, 0) if j >= 0 else 0


def op(A, j, n, s):
    return (
        (n + s - 6) * (n + s + 7) * at(A, j, n)
        - 2 * (n + 1) * (n + 1 + s) * at(A, j, n + 1)
        + 12 * (n + 1) * at(A, j - 1, n + 1)
        - (n + 2) * (n + 1) * at(A, j - 2, n + 2)
    )


def logarithm(A, j, n, s):
    return (
        (2 * n + 2 * s + 1) * at(A, j, n)
        - (4 * n + 4 + 2 * s) * at(A, j, n + 1)
        + 12 * at(A, j - 1, n + 1)
        - (2 * n + 3) * at(A, j - 2, n + 2)
    )


def solve(S, s):
    """Solve Y=M log r+P from the highest source power to the second root."""
    M = [{} for x in S]
    P = [{} for x in S]
    top = 6 - s
    bot = -7 - s
    for j in range(len(S)):
        for n in range(max(max(S[j], default=top), top), bot - 1, -1):
            d = (n - top) * (n - bot)
            if d:
                M[j][n] = -op(M, j, n, s) / Q(d)
            else:
                assert op(M, j, n, s) == 0
            v = at(S, j, n) - op(P, j, n, s) - logarithm(M, j, n, s)
            if d:
                P[j][n] = v / Q(d)
            else:
                M[j][n] = v / Q(2 * n + 2 * s + 1)
    return tuple([b[i] for b in M] for i in (top, bot))


def beta(s, alpha, N):
    z = [Q(0)] * N
    z[1] = 12 * alpha * H6[2 - s]
    for t in range(1, 7):
        for j in range(N - 1, 1, -1):
            z[j] += z[j - 2] * Q(t * t - 36, t * t)
    return z


def radial(record, s, alpha):
    R, U, S = [rows(record[x]) for x in ("laurent", "regular", "source")]
    assert all(n + j <= 8 - s for j, src in enumerate(S) for n in src)
    N = len(R)
    for j in range(N):
        lo = min([*R[j], *S[j], *U[j], -10]) - 4
        for n in range(lo, 9):
            assert not op(U, j, n, s)
            assert op(R, j, n, s) + 13 * alpha * at(U, j, n) == at(S, j, n)
    a, b = solve(S, s)
    assert a == [alpha] + [0] * (N - 1)
    assert b == beta(s, alpha, N)


def audit(data=DATA):
    table = static_table(data)
    cases = read("channels_u15.json", data)
    for case in cases:
        values = neutral(case["input"], table)
        for s, k, scale in ((2, "G", Q(15, 2)), (1, "E", 1)):
            row = case[k]
            alpha = values[2 - s] * scale
            assert [Q(x) for x in row["alpha"]] == [alpha] + [0] * 15
            radial(row, s, alpha)
    for name, N, count in (("decaying.json", 7, 48), ("growing.json", 16, 16)):
        z = read(name, data)
        assert len(z) == count
        for item in z.values():
            r = rows(item["source"])
            assert len(r) == N
            assert all(n + j <= item["leading"] for j, row in enumerate(r) for n in row)
            a, b = solve(r, item["spin"])
            assert not any(a + b)
        print(name, count, "independent homogeneous insertions with both log residues zero")
    z = read("leak_u14.json", data)
    assert len(z) == 6
    for row in z:
        for k, s in (("G", 2), ("E", 1)):
            S = rows(row[k])
            assert len(S) == 15
            assert all(n + j <= 4 + row["degree"] - s for j, U in enumerate(S) for n in U)
            a, b = solve(S, s)
            assert not any(a + b)
    print("All 12 lower-dictionary output projections log-free.")
    print("Direct log recurrences verified for all 82 sources.")


if __name__ == "__main__":
    audit()
