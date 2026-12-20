"""Exact examples and boundary checks. Uses the Python standard library."""
from copy import deepcopy
from fractions import Fraction as F
from raw import EXAMPLES, SLOTS, load, reduced


def check(flag, what):
    if not flag:
        raise ArithmeticError(what)


def test_examples():
    for name, reference in load(EXAMPLES / "expected.json").items():
        data = load(EXAMPLES / (name + ".json"))
        result = reduced(data)
        expected = reference["ordinary_over_P"]
        for n in range(abs(data["m"]), data["through"] + 1):
            for slot in SLOTS:
                want = expected.get(str(n), {}).get(slot, ["0", "0"])
                check(result["ordinary_over_P"][str(n)][slot] == want,
                      f"{name}, degree {n}, {slot}")
        check(result["pairing_over_P"] == reference["pairing_over_P"],
              f"{name}, signed pairing")
        # Reversing m changes the sign of the absorptive response, but not
        # this in-phase map for the same complex growth coefficients.
        reverse = reduced(dict(data, m=-data["m"]))
        check(reverse["ordinary_over_P"] == result["ordinary_over_P"], name)
        padded = reduced(dict(data, through=data["through"]+1))
        for n, row in result["ordinary_over_P"].items():
            check(padded["ordinary_over_P"][n] == row, f"{name}, zero padding")
        print("PASS ", name)


def test_symmetries():
    charged = load(EXAMPLES / "charged.json")
    original = reduced(charged)
    reflected = deepcopy(charged)
    reflected["Q"] = -F(charged["Q"])
    for row in reflected["growth"].values():
        for key in row:
            if key.endswith("_e"):
                row[key] = [-F(x) for x in row[key]]
    answer = reduced(reflected)
    for degree, row in original["ordinary_over_P"].items():
        for slot, pair in row.items():
            sign = -1 if slot.endswith("_e") else 1
            check([F(x)*sign for x in pair] ==
                  [F(x) for x in answer["ordinary_over_P"][degree][slot]],
                  "charge reflection")
    # Changing the length unit by a factor of two transforms g_l as length^-l.
    scaled = deepcopy(charged)
    for key in ("M", "Q", "a"):
        scaled[key] = 2*F(scaled[key])
    for degree, row in scaled["growth"].items():
        for slot in row:
            row[slot] = [F(x)/2**int(degree) for x in row[slot]]
    answer = reduced(scaled)
    for degree, row in original["ordinary_over_P"].items():
        for slot, pair in row.items():
            # P carries one power of length.
            check([F(x)*2**int(degree) for x in pair] ==
                  [F(x) for x in answer["ordinary_over_P"][degree][slot]],
                  "length scaling")
    check(answer["pairing_over_P"] == original["pairing_over_P"], "pairing scale")
    print("PASS  charge reversal and length scaling")


def test_domain():
    data = load(EXAMPLES / "neutral.json")
    check(reduced(dict(data, growth={"3": {}}))["pairing_over_P"] == "0", "zero vector")
    for change in [{"m": 1}, {"a": 0}, {"a": 1}, {"Q": 1}, {"through": 2},
                   {"growth": {"4": {"unknown": 1}}}]:
        try:
            reduced(dict(data, **change))
        except ValueError:
            continue
        raise ArithmeticError(f"Invalid input accepted: {change}")
    print("PASS  zero vector and domain checks")


if __name__ == "__main__":
    test_examples()
    test_symmetries()
    test_domain()

