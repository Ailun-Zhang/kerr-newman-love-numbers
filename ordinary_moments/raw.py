"""Raw growing logs to in-phase ordinary moments at one signed azimuth.

All angular, charge and spin algebra uses fractions. Only the final common
scale P = pi*m*a*coth(pi*m*a/d) requires a numerical evaluation. Call
reduced(data) for exact rational data or evaluate(data, digits=30) for the
physical ordinary coefficients as decimal strings.
"""
from __future__ import annotations

import argparse
from fractions import Fraction as F
from functools import lru_cache
from math import comb, factorial
from pathlib import Path
import json

EXAMPLES = Path(__file__).resolve().parent / "examples"
SLOTS = ("E_g", "E_e", "W_g", "W_e")


def scalar(value):
    if isinstance(value, bool):
        raise ValueError("Use a rational real number, not a Boolean.")
    return F(str(value))


def amplitude(value):
    if isinstance(value, (list, tuple)):
        if len(value) != 2:
            raise ValueError("A Fourier amplitude requires [real, imaginary].")
        return tuple(map(scalar, value))
    return (scalar(value), F(0))


def parse(data):
    required = {"M", "Q", "a", "m", "growth"}
    if not isinstance(data, dict) or not required <= data.keys():
        raise ValueError("Provide M, Q, a, m and growth.")
    if data.keys() - required - {"through"}:
        raise ValueError("Unexpected parameter in the input.")
    M, Q, a = (scalar(data[k]) for k in ("M", "Q", "a"))
    m = data["m"]
    if type(m) is not int or abs(m) < 2:
        raise ValueError("m must be a signed integer with |m| >= 2.")
    if M <= 0 or a == 0 or M*M <= Q*Q + a*a:
        raise ValueError("Require M>0, 0<|a| and a^2+Q^2<M^2.")
    values = data["growth"]
    if not isinstance(values, dict) or not values:
        raise ValueError("growth must be a nonempty degree-to-components object.")
    modes = {}
    for key, row in values.items():
        n = int(key)
        if str(n) != str(key) or n < abs(m) or n in modes:
            raise ValueError("Use distinct integer degrees at least |m|.")
        if not isinstance(row, dict) or set(row) - set(SLOTS):
            raise ValueError("Allowed components are E_g, E_e, W_g and W_e.")
        modes[n] = tuple(amplitude(row.get(slot, 0)) for slot in SLOTS)
    last = data.get("through", max(modes))
    if type(last) is not int or last < max(modes):
        raise ValueError("through must include every supplied degree.")
    indices = range(abs(m), last + 1)
    growth = {n: modes.get(n, ((F(0), F(0)),)*4) for n in indices}
    return M, Q, a, m, indices, growth


@lru_cache(maxsize=None)
def weight(l, m):
    h = abs(m)
    return F(factorial(l+h) * factorial(l-h) * 4**l,
             comb(2*l, l)**2 * factorial(l)**2)


def boost(v, M, Q):
    """Numerator of B. Passing -Q instead gives the numerator of B^{-1}."""
    eg, ee, wg, we = v
    return M*eg + Q*ee, Q*eg + M*ee, M*wg + Q*we, Q*wg + M*we


def rotation(v, power):
    """The parity rotation (E,W) -> (-W,E), raised to an integer power."""
    eg, ee, wg, we = v
    return (v, (-wg, -we, eg, ee), (-eg, -ee, -wg, -we),
            (wg, we, -eg, -ee))[power % 4]


def block(v, l, n, m, a, transpose=False):
    """One raw decay block D_ln or its weighted transpose at indices n,l."""
    if l == n:
        return v
    r = l - n
    # D uses (-a J_2)^r. Taking a real parity transpose changes -a to +a.
    coeff = (-a)**r * F(2*n+1, n+1)
    if transpose:
        coeff = a**r * F(2*n+1, n+1) * weight(l, m)/weight(n, m)
    gravity = coeff * F(l*(l+1) - n*(n+1) + 2, n+2)
    return tuple(x*c for x, c in zip(rotation(v, r), (gravity, coeff)*2))


def transfer(n, m, a, d2):
    """The two entries of Lambda/P at degree n, in seed species order."""
    f = factorial
    c = F(4**n * f(n+2) * f(n-2) * f(n)**2, f(2*n+1) * f(2*n))
    for k in range(1, n+1):
        c *= d2 + (m*a/k)**2
    return c, -c*F(n-1, n+2)


def add_terms(terms):
    return tuple(sum(row, F(0)) for row in zip(*terms))


def component(growth, M, Q, a, m, indices, parity):
    """One Fourier quadrature, with both spatial parity pairs retained."""
    b2 = M*M-Q*Q
    raw = {n: tuple(c[parity] for c in growth[n]) for n in indices}
    seed = {n: boost(raw[n], M, -Q) for n in indices}
    alpha = {}
    separated = {}
    norm = F(0)
    for n in indices:
        alpha[n] = add_terms(block(seed[l], l, n, m, a, True)
                             for l in indices if l >= n)
        values = transfer(n, m, a, b2-a*a)*2
        separated[n] = tuple(x*c for x, c in zip(alpha[n], values))
        norm += weight(n, m)*sum(abs(c)*x*x for x, c in zip(alpha[n], values))/b2
    ordinary = {}
    for l in indices:
        tail = add_terms(block(separated[n], l, n, m, a)
                         for n in indices if n <= l)
        ordinary[l] = tuple(x/b2 for x in boost(tail, M, Q))
    return alpha, ordinary, norm


def reduced(data):
    """Return b*alpha, r_parallel/P and the weighted pairing/P exactly.

    Each output slot consists of a real and an imaginary Fourier coefficient.
    P=pi*m*a/tanh(pi*m*a/d). Both powers of the boost denominator combine
    into b^2 in the physical moment. Only rational arithmetic is needed.
    """
    M, Q, a, m, indices, growth = parse(data)
    ar, rr, vr = component(growth, M, Q, a, m, indices, 0)
    ai, ri, vi = component(growth, M, Q, a, m, indices, 1)
    left, imag = F(0), F(0)
    for n in indices:
        for j, (x, y) in enumerate(growth[n]):
            w = weight(n, m) * (1 if j % 2 == 0 else -1)
            left += w * (x*rr[n][j] + y*ri[n][j])
            imag += w * (x*ri[n][j] - y*rr[n][j])
    nonzero = any(c for v in growth.values() for pair in v for c in pair)
    if imag or left != vr+vi or (nonzero and left <= 0):
        raise ArithmeticError("Failed the exact weighted sign or congruence check.")

    def slots(real, imaginary):
        return {str(n): {s: [str(real[n][j]), str(imaginary[n][j])]
                         for j, s in enumerate(SLOTS)} for n in indices}

    return {"m": m, "ma": str(m*a), "b2": str(M*M-Q*Q), "d2": str(M*M-Q*Q-a*a),
            "b_alpha_seed": slots(ar, ai), "ordinary_over_P": slots(rr, ri),
            "pairing_over_P": str(left), "positive_sum_over_P": str(vr+vi)}


def evaluate(data, digits=30):
    """Numerical physical outputs, retaining the exact calculation until scaling."""
    from mpmath import mp
    if type(digits) is not int or digits < 2:
        raise ValueError("digits must be an integer of at least two.")
    result = reduced(data)
    with mp.workdps(digits+16):
        def number(s):
            v = F(s)
            return mp.mpf(v.numerator)/v.denominator

        def fmt(value):
            return mp.nstr(value, digits)

        def scale(records, factor):
            return {n: {s: [fmt(number(x)*factor) for x in pair]
                        for s, pair in row.items()} for n, row in records.items()}

        b, d = (mp.sqrt(number(result[k])) for k in ("b2", "d2"))
        p = mp.pi*number(result["ma"])
        P = p/mp.tanh(p/d)
        return {"m": result["m"], "b": fmt(b), "d": fmt(d), "P": fmt(P),
                "alpha_seed": scale(result["b_alpha_seed"], 1/b),
                "ordinary": scale(result["ordinary_over_P"], P),
                "pairing": fmt(P*number(result["pairing_over_P"])),
                "positive_sum": fmt(P*number(result["positive_sum_over_P"]))}


def load(path):
    return json.loads(path.read_text(encoding="utf8"), parse_float=str)


def display(answer, exact):
    """Compact terminal table. JSON mode retains the complete seed vector."""
    def value(pair):
        x, y = pair
        if not F(y):
            return x if F(x) else "0"
        if not F(x):
            return y+"i"
        return x+("+" if F(y) > 0 else "")+y+"i"

    output = "ordinary_over_P" if exact else "ordinary"
    label = "r_parallel / P" if exact else "r_parallel"
    pairing = "pairing_over_P" if exact else "pairing"
    print(f"m = {answer['m']},  {label}")
    rows = [["l", *SLOTS]]
    for degree, row in answer[output].items():
        rows.append([degree, *(value(row[s]) for s in SLOTS)])
    widths = [max(map(len, column)) for column in zip(*rows)]
    for row in rows:
        print("  ".join(v.rjust(w) for v, w in zip(row, widths)))
    print(f"{pairing} = {answer[pairing]}")
    print("Exact weighted identity passed.")


def main():
    parser = argparse.ArgumentParser(description="Convert finite raw log vectors to ordinary moments.")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--example", choices=("neutral", "current", "charged"), default="neutral")
    group.add_argument("--input", type=Path, help="Read a JSON object in the examples format")
    parser.add_argument("--json", action="store_true", help="Print complete vectors in JSON")
    parser.add_argument("--exact", action="store_true", help="Use exact fractions with the common P removed")
    parser.add_argument("--digits", type=int, default=15, help="Significant digits for the decimal display")
    args = parser.parse_args()
    path = args.input or EXAMPLES / (args.example + ".json")
    try:
        data = load(path)
        output = reduced(data) if args.exact else evaluate(data, args.digits)
    except (ValueError, TypeError, OSError, ArithmeticError, ImportError) as exc:
        parser.error(str(exc))
    if args.json:
        print(json.dumps(output, indent=2))
    else:
        display(output, args.exact)


if __name__ == "__main__":
    main()

