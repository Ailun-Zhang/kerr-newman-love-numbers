"""Independent linear map from homogeneous lower data to final decay."""

from secular import (
    bg,
    no,
    eq,
    extend,
    empty,
    calc,
    build,
    plus,
    logder,
    incident,
    axis_solve,
    u,
    unit,
    z,
    scale,
    zero,
    Qrat,
)
from kerr_waves import mode


def change(pair, dP, mP, leg, dL, mL):
    state = {0: bg}
    assert no(eq(pair, dP, mP))
    assert no(eq(leg, dL, mL))
    extend(state, 1, *pair, dP, mP)
    extend(state, 2, *leg, dL, mL)
    extend(state, 3, *empty(), dP + dL, mP + mL)
    src = calc(state, 3, dP + dL, mP + mL)
    val, waves, logs, _pivs = build(dP + dL, mP + mL, src, True)
    extend(state, 3, *val, dP + dL, mP + mL)
    assert no(plus(calc(state, 3, dP + dL, mP + mL), logder(waves, dP + dL, mP + mL))) and no(
        eq(waves, dP + dL, mP + mL)
    )
    return logs


def allzero(rank=3):
    assert rank in (2, 3)
    K = -Qrat(8, 35) * u * (1 - 8 * u * u) * (1 - 5 * u * u / 4)
    expected = {4: -Qrat(2336, 735) * u**3, 3: -Qrat(576, 25) * u**3, 2: -8 * u, 1: -12 * u}
    if rank == 2:
        K = -Qrat(16, 15) * u * (1 - 3 * u**2)
    probe = incident(rank, rank)
    for k in range(4, -2 * rank - 2, -1):
        l = max(k, -k - 1)
        leg = (l, 4 if l % 2 else 3) if l else (0, 0 if k == 0 else 2)
        pair = axis_solve(empty(), choice={k: {leg: u if l % 2 else unit}})
        logs = change(pair, 4, 0, probe, rank, rank)
        assert set(logs) <= {-rank - 1}
        assert not logs.get(-rank - 1, zero) - K * expected.get(k, zero) * rank / 3, (k, logs)
    pair = axis_solve(empty(), frame=u)
    logs = change(pair, 4, 0, probe, rank, rank)
    assert set(logs) == {rank} and not logs[rank] - rank * u
    print(6 + 2 * rank, "free axisymmetric columns and one angular relabeling passed.")


def allpairs():
    for l0, mP, dL, mL in [(5, 5, 2, -2), (2, 1, 2, 2)]:
        probe = incident(dL, mL)
        for l in range(l0, 6):
            for k in (l, -l - 1):
                pair = scale(mode(l, mP, not (l % 2), k < 0), z ** (5 - k))
                logs = change(pair, 5, mP, probe, dL, mL)
                assert not logs, (l, mP, k, logs)
    print("Ten additional modes on the two nonaxisymmetric pairs passed.")


if __name__ == "__main__":
    allzero()
    allpairs()
