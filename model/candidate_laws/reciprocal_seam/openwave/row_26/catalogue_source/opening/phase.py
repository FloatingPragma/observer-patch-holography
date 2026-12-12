"""Two source phases calibrate the pulse without a normal mode fit."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
import json
from . import price as p

HERE = p.HERE


def data():
    raw = (HERE / "readings.json").read_bytes()
    source = json.loads(raw)
    assert source["manifest_sha256"] == p.send.m.PIN
    _, patches, _ = p.send.m.source_data()
    rows = []
    for case in source["cases"]:
        patch = next(x for x in patches if x["ids"][:2] == case["faces"])
        src = next(
            i for i, t in enumerate(patch["taps"]) if [t[0], t[3]] == case["partners"]
        )
        j = next(i for i, t in enumerate(patch["taps"]) if t[:6] == case["receiver"])
        pulse = [int(i == src) for i in range(len(patch["taps"]))]
        k = [9 * (x - y) for x, y in zip(pulse, p.send.step(patch, pulse), strict=True)]
        sides = (patch["left"][src], patch["right"][src])
        assert min(sides) >= 0 and sides[0] != sides[1]
        # A merged face may have strictly fewer sides than corners.
        assert patch["complete"] and all(
            min(x, y) >= 0
            for x, y in zip(patch["left"], patch["right"], strict=True)
            if x in sides or y in sides
        )
        K = k[src]
        K2 = sum(x * x for x in k)
        assert K == sum(F(6, patch["corners"][f]) for f in sides)
        d2 = K / 108
        d3 = (2 * K - K2 / 9) / 108
        weight = 108 * d2 / K
        assert weight == 1
        expect = -k[j] / 6
        assert expect == F(case["mean_electric"])
        values = []
        for row in case["trials"]:
            phases = []
            for gain in map(F, row["field_change_if_moved"]):
                first = -gain / 3
                second = 2 * first + d2
                third = 2 * second - first + d3
                assert max(map(abs, (first, second, third))) < 1
                phases.append([str(v) for v in [first, second, third]])
            values.append(dict(colours=row["colours"], by_gain_endpoint=phases))
        rows.append(
            dict(
                faces=case["faces"],
                K=str(K),
                K2=str(K2),
                mixed=str(k[j]),
                first_difference_change=str(d2),
                second_difference_change=str(d3),
                mean_electric=str(expect),
                trials=values,
            )
        )
    return dict(
        manifest_sha256=p.send.m.PIN, price_sha256=sha256(raw).hexdigest(), cases=rows
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable the phase checks")
    result = data()
    if args.verify:
        assert p.send.m.matches(HERE / "phases.json", result)
        print("Verified source phases, work and first exterior readings.")
    else:
        print(json.dumps(result, indent=2))
