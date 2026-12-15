"""Regenerate one independent group of rational field tables in the working directory."""

import json, sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run Python without the optimization flag.")


def save(name, rows):
    target = Path(name)
    if target.exists():
        raise FileExistsError("Regeneration needs an empty working directory.")
    records = json.loads(json.dumps(rows, default=str))
    target.write_text(
        json.dumps(records, sort_keys=True, indent=1) + "\n", encoding="utf-8", newline="\n"
    )


def generate(group):
    samples = ((1, 0, 1, 1), (0, 1, 1, 1), (1, 1, 1, 1))
    if group == "sources":
        from neutral import driver

        save("channels_u15.json", [driver(v) for v in samples])
    elif group in ("growing", "decaying"):
        from freedom import sweep

        save(group + ".json", sweep(growing=group == "growing"))
    elif group == "incident":
        from freedom import check

        save("leak_u14.json", [check(l, v) for l in (2, 3) for v in samples])
    elif group == "upper":
        from upper2246 import upper_cases

        save("upper.json", list(upper_cases()))
    elif group == "charged":
        from charged_cases import positive_cases
        from negative_charge import negative_case
        from itertools import chain

        rows = []
        for row in chain(positive_cases(), (negative_case(),)):
            print("Charged field", row["Q"], "/", row["M"], row["v"], row["w"], flush=True)
            rows.append(row)
        save("charged.json", rows)
    else:
        raise ValueError(group)


if __name__ == "__main__":
    generate(sys.argv[1])
