"""Keep the c5 magnetic cross term in the disjoint terminal exchange."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import sqrt

from ...row_04.confined_birth.acquire import cases
from . import compare

HERE = compare.HERE


def direct(p, target, kick, writer, transfer):
    # Run the field difference of the two writer openings. No fit to prices.
    sides = list(zip(p["left"], p["right"], strict=True))
    E = [Q(transfer if i == writer else 0) for i in range(len(sides))]
    B = [Q(0)] * len(p["corners"])
    a, b = sides[target]
    assert (a, b) == (0, 1)
    raw, full = [], []
    for n in range(17):
        raw.append(kick * E[target] / 9)
        full.append(raw[-1] - kick * (B[a] - B[b]) / 54)
        if n == 16:
            break
        for e, (x, y) in zip(E, sides, strict=True):
            B[x] -= 2 * e / p["corners"][x]
            if y >= 0:
                B[y] += 2 * e / p["corners"][y]
        E = [
            e + (B[x] - (B[y] if y >= 0 else 0)) / 3
            for e, (x, y) in zip(E, sides, strict=True)
        ]
    return raw, full


def schedule(values):
    out = []
    for num in [4250, 4251, 5000, 5313, 5315]:
        q = Q(num, 10000)
        electric = 7 * q / (9 - 11 * q + 9 * q * q)
        work = (1 + q) * electric / 2
        partial = (1 - q) * sum(v * q**i for i, v in enumerate(values))
        tail = Q(53, 25) * q ** len(values)
        assert abs(work - partial) < tail
        out.append(
            dict(
                q=float(q),
                electric=float(electric),
                work=float(work),
                late_work=float(work / q),
                first_17=float(partial),
                tail=float(tail),
            )
        )
        if num == 5313:
            assert partial + tail < Q(1, 2)
        if num == 5315:
            assert partial - tail > Q(1, 2)
    return out


def _work_inputs(record):
    # Bind the provenance, ordered contexts and all work inputs exactly.
    # The full receipt, including phase fits, is replayed in test_crossing.
    keys = ("release", "manifest_sha256", "hashes", "half_q")
    fields = ("faces", "to", "writer", "other", "stationary", "price1")
    inputs = {k: record[k] for k in keys}
    inputs["comparisons"] = [
        {k: row[k] for k in fields} for row in record["comparisons"]
    ]
    return inputs


def run():
    raw = (HERE / "result.json").read_bytes()
    parent = _work_inputs(json.loads(raw))
    replay = _work_inputs(compare.run(False))
    assert json.dumps(replay, sort_keys=True) == json.dumps(parent, sort_keys=True)
    matched = []
    ratios = []
    for row, p, j, w in cases():
        for i in w:
            if i == j:
                continue
            pair = [row[8][i][x] for x in (0, 3)]
            cases_here = [
                v
                for v in parent["comparisons"]
                if v["faces"] == row[:2] and v["writer"] == pair
            ]
            assert cases_here
            e, h = direct(p, j, w[j], i, w[i])
            mean = Q(cases_here[0]["stationary"])
            assert e == compare.price_prediction(Q(11, 18), -9 * mean, 17)
            assert h[0] == 0 and h[1] == e[1] / 2 != 0
            assert all(2 * h[k] == e[k] + e[k - 1] for k in range(1, 17))
            assert all(
                Q(c["price1"]) == e[1] and Q(c["stationary"]) == mean
                for c in cases_here
            )
            ratios.append([v / mean for v in h])
            matched.extend(cases_here)
    assert (
        len(matched) == 16 and len(ratios) == 14 and all(r == ratios[0] for r in ratios)
    )
    return dict(
        manifest_sha256=parent["manifest_sha256"],
        parent_sha256=sha256(raw).hexdigest(),
        writers=len(ratios),
        contexts=len(matched),
        direct_counts=17 * len(ratios),
        electric_half=parent["half_q"],
        work_half=(9 - sqrt(63)) / 2,
        late_work_half=1 - sqrt(7) / 3,
        schedule=schedule(ratios[0]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    path = HERE / "work.json"
    out = json.dumps(run(), indent=2) + "\n"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("All signed field comparisons and price controls passed.")
