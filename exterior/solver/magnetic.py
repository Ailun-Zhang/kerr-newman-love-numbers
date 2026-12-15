"""A physical cross-check with an independent uniform magnetic or rotational anchor.
B=i Bhat in the code, so A_w=+Bhat*S*r²/2. Rigid rotation omega=i Ohat gives
g_tw=−Ohat*S*r². Charge e is defined by A_t=−V."""

from stationary import *


def magnetic_field(oh=0, B=1):
    res = empty()
    out = empty()
    for n in range(7):
        fixed = {}
        if not n:
            fixed = {(1, 4): {(0, 0): f.fmpq(-oh)}, (1, 8): {(0, 0): f.fmpq(B, 2)}}
        if n == 1:
            fixed = {(0, 0): {}, (0, 6): {}}
        rhs = level(res, n)
        sol, free, terms, lg = solve(rhs, 1 - n, 0, 2 + n, fixed)
        a = scale(sol, z**n)
        out = plus(out, a)
        res = plus(res, eq(a, 1, 0))
        assert not level(res, n)
    return out


def mixed_b(h, p, m=2):
    d = {0: bg}
    extend(d, 1, *h, 1, 0)
    extend(d, 2, *p, 2, m)
    extend(d, 3, *empty(), 3, m)
    src = calc(d, 3, 3, m)
    out = empty()
    res = src
    for n in range(7):
        fixed = {}
        if n == 0:
            fixed = {(3, 4): {}, (3, 8): {}}
        if n == 1:
            fixed = {(2, 0): {}, (2, 6): {}}
        k = 3 - n
        sol, free, terms, lg = solve(level(res, n), k, 2, 3 + n, fixed, log=(k == -3))
        part = scale(sol, z**n)
        out = plus(out, part)
        res = plus(res, eq(part, 3, m))
        for symbol, coef in lg.items():
            lead = scale(generator(symbol, 2, m), z**n * coef)
            step = scale(plus(eq(lead, 4, m), scale(eq(lead, 2, m), -1)), f.fmpq(1, 2))
            res = plus(res, step)
        assert not level(res, n)
    return lg


def run():
    h = {key: magnetic_field(*key) for key in ((0, 1), (1, 0))}
    for k in ("G", "E"):
        test = solve_fields(2, 2, spec=k)[0]
        for (o, B), hh in h.items():
            lg = mixed_b(hh, test)
            norm = f.fmpq(128, 15) * u * (q * B + o) * (1 - q * q - 3 * u * u)
            wanted = {
                "g": norm * ((1 + q * q / 4) if k == "G" else -5 * q / 4),
                "A": norm * (5 * q / 4 if k == "G" else -q * q - f.fmpq(1, 4)) / 2,
            }
            remainder = {j: lg.get(j, zero) - val for j, val in wanted.items()}
            assert not any(remainder.values()), remainder
            print(k, o, B, "result", lg, "diff", remainder, flush=True)


if __name__ == "__main__":
    run()
