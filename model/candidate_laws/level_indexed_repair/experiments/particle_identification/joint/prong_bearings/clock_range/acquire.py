"""Funded reciprocal clock tests on copies of the original retained-pair captures."""

from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
p = runpy.run_path(str(HERE.parent / "acquire.py"))
U, F, doors, lab, sphere, grant, issue = (
    p[k] for k in ("U", "F", "DOORS", "lab", "sphere", "funded", "issues")
)
PLAN = "2a4897b7bf1217e942276e20149b68e896cf2ed51bd6c838f8dac8c84d586a51"


def load(f):
    return json.loads(gzip.decompress(f.read_bytes()))


def pilots(a, b):
    return next(n for n in sphere.chart(a) if n != b and not sphere.drain(n // 2))


def arm(bank, ids, a, b, x, y, mode):
    calibration = mode.startswith("pilot")
    z = (
        next(n for n in sphere.chart(b) if n not in (a, y) and not sphere.drain(n // 2))
        if mode.startswith("pilot-")
        else None
    )
    # Equal grants on the three short siblings, including the no-request blank.
    quantity = 32 if calibration else 17
    grants = [h for h in (a, b, x, y) for _ in range(quantity)]
    if z is not None:
        assert a not in sphere.chart(z)
        grants += [z] * 13
    cp = grant(bank, ids, grants)
    old = lab["counts"](cp)

    def turn(h, n=1):
        assert lab["mounted"](cp, [ids[h]] * n) == 0

    if calibration:
        for i in range(9):
            turn(x, 3)
            turn(a, 3)
            turn(y, 3)
            if i == 6 and mode == "pilot-held":
                turn(z, 12)
            turn(b, 3)
            if i == 6 and mode == "pilot-prompt":
                turn(z, 12)
        turn(x, 3)
    else:
        turn(x, 3)
        turn(y, 3)
        before = int(cp.credit[ids[b]])
        if mode != "blank":
            turn(a)
        got = int(cp.credit[ids[b]]) - before
        assert got == int(mode != "blank")
        if mode == "held":
            turn(y, 12)
        if got:
            turn(b)
        if mode != "held":
            turn(y, 12)
    return lab["delta"](cp, old)


def capture(width, contrast):
    old = load(HERE.parent / "books.json.gz")
    reporters = load(HERE.parents[1] / "recurring_charge/books.json.gz")["reporters"]
    rows = []
    for priority in range(2):
        bare, ids, _ = lab["apparatus"](width, priority, False, reporters)
        stock = np.zeros_like(bare.a.stock)
        hand = np.zeros_like(bare.a.hand)
        for d in doors:
            stock[ids[d]] = 1
            hand[ids[d]] = sphere.chart(d).index(U)
        cold = sphere.Settlement(
            replace(bare.a, stock=stock, hand=hand, mask=np.zeros_like(bare.a.mask))
        ).advance()
        inverse = {k: v for v, k in ids.items()}
        roster = {}
        trials = {}
        for j, v in enumerate(doors):
            prev = old[priority][f"2/{j}"]
            bank = grant(cold, ids, prev["grants"])
            assert issue(bank, ids, [F] * (3 * (2 + j))) == prev["source"]
            assert issue(bank, ids, [U] * j) == prev["prep"]
            assert int(bank.stock[ids[U]]) == 2
            for a, b in ((U, v), (v, U)):
                x, y = pilots(a, b), pilots(b, a)
                assert len({a, b, x, y}) == 4
                assert a not in sphere.chart(y) and b not in sphere.chart(x)
                cases = {
                    s: arm(bank, ids, a, b, x, y, s)
                    for s in (
                        ("pilot-prompt", "pilot-held")
                        if contrast
                        else ("prompt", "held", "blank", "pilot")
                    )
                }
                homes = {int(k) for words in cases.values() for k in words}
                for h in homes:
                    i = ids[h]
                    roster[str(h)] = [
                        [
                            inverse[int(k)] if k != bare.a.sink else None
                            for k in bare.near[i]
                        ],
                        [inverse[int(k)] if k >= 0 else None for k in bare.priority[i]],
                    ]
                start = {
                    str(h): [int(bank.credit[ids[h]]), int(bank.debit[ids[h]])]
                    for h in homes
                }
                trials[f"{j}/{a}"] = dict(ends=[a, b, x, y], starts=start, cases=cases)
        rows.append(dict(priority=priority, roster=roster, trials=trials))
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    assert (
        sha256((HERE / "PILOT_CONTROL.md").read_bytes()).hexdigest()
        == "2c421832d1ce4e734471b9d32da3c7b1a02da60a9597fee9b2fbad995645b8f2"
    )
    for contrast, filename in (
        (False, "books.json.gz"),
        (True, "pilot-contrast.json.gz"),
    ):
        result = capture(5, contrast)
        assert result == capture(9, contrast)
        data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        f = HERE / filename
        if sys.argv[1:] and not f.exists():
            with f.open("xb") as stream:
                stream.write(gzip.compress(data, mtime=0))
        assert gzip.decompress(f.read_bytes()) == data
    print("144 native branches agree across widths 5 and 9 (72 cases per collar).")
