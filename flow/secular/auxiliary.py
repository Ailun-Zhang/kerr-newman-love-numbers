"""Check a third probe of the same secular change and angular calibration."""

import math
import os

os.environ["KN_SECULAR_DEGREE"] = "4"
from secular import Qrat, experiment, u


def main():
    l = 4
    _, _, logs, _ = experiment(probe=l)
    h = Qrat(
        4**l * math.factorial(l) ** 2 * math.factorial(l + 2) * math.factorial(l - 2),
        math.factorial(2 * l) * math.factorial(2 * l + 1),
    )
    K = -u * l * h
    for j in range(1, l + 1):
        K *= 1 + u * u * (1 - Qrat(l * l, j * j))
    A = Qrat(54598144, 353925) * u * u - Qrat(175616, 70785)
    assert set(logs) == {6, 5, 4, -5}
    assert not (logs[6] - Qrat(384, 65) or logs[5] - Qrat(12288, 715) * u)
    assert not logs[4] - A + l * Qrat(512, 945) * u**3
    assert not logs[-5] - K * (-2 * A + l * 64 * u * (45360 + 132277 * u * u) / 99225)
    print("PASS third probe, through grade 13.")


if __name__ == "__main__":
    main()
