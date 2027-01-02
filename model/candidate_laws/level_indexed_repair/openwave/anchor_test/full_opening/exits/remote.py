"""Audit every ordinary opening, native signed contact and competing one-unit offer."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "read.py"))
ACQ = run_path(str(HERE / "acquire_remote.py"))
W = 16
SITES = X["SITES"]
DIGEST = "e41d088e851b65afeb6666566dead4cc637985908068f878df59ce55769666b2"


def payers(z, slots):
    return [slots[W][op - 251] for op in bytes.fromhex(z.get(str(W), "")) if op >= 251]


def check():
    raw = decompress((HERE / "remote.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    assert ACQ["SEEDS"] == (4, *range(128, 384)) and ACQ["W"] == W
    tally = Counter()
    examples = {}
    for expect, (seed, plain, cases, records) in zip(
        ACQ["SEEDS"], json.loads(raw), strict=True
    ):
        assert expect == seed
        slots, hand, lane = X["initial"](seed, 0, plain)
        assert list(ACQ["pairs"](seed, X["DOORS"], hand)) == list(map(tuple, cases))
        if seed != 4:
            tally["openings"] += bool(cases)
            tally["pairs"] += len(cases)
        assert bool(cases) == bool(records)
        if not cases:
            continue
        table = {}
        funds = {}
        for key, (prep, fixed, tests) in zip(ACQ["menus"](cases), records, strict=True):
            assert tuple(prep) == key and len(tests) == 38
            end = X["trace"](hand, slots, lane, [(u,) for u in prep], fixed)
            for u, page in enumerate(tests):
                X["trace"](end, slots, lane, [(u,)], [page])
            table[key] = tests
            funds[key] = sum(len(payers(z, slots)) for z in fixed)
            if len(key) == 1 and any(key[0] in p for p in cases):
                x = key[0]
                assert fixed == [{str(x): bytes([248 + hand[x]]).hex()}]
                assert [v for v in SITES if hand[v] != end[v]] == [x]
        for a, b in cases:
            assert table[a, b] == table[b, a] and funds[a, b] == funds[b, a] == 0
            for u in SITES:
                if u in (a, b, W):
                    continue

                def charge(key):
                    return len(payers(table[key][u], slots))

                z, A, B, AB, AA, BB = counts = tuple(
                    charge(p) for p in ((), (a,), (b,), (a, b), (a, a), (b, b))
                )
                cheap = [v for v in SITES if charge((v,)) >= 3]
                total = max(charge((v,)) + funds[v,] for v in SITES)
                if seed == 4:
                    if u == 0:
                        assert counts == (0, 1, 0, 3, 1, 2) and cheap == [16, 24]
                    continue
                status = (
                    "short"
                    if AB < 3
                    else "blank"
                    if z >= 3
                    else "single"
                    if max(A, B) >= 3
                    else "rival"
                    if cheap
                    else "exact"
                )
                for group in ("all", "primary") if u == 0 else ("all",):
                    tally[group, status] += 1
                    if status == "exact":
                        assert not cheap and z < 3 and A < 3 and B < 3 and AB >= 3
                        tally[group, "duplicates"] += max(AA, BB) < 3
                        tally[group, "all timings"] += total < 3
                if status == "exact" and (u == 0 or (seed, u) == (374, 1)):
                    credits = sum(op % 8 >= 3 for op in bytes.fromhex(plain[str(W)]))
                    response = payers(table[a, b][u], slots)
                    trail = X["RUN"](X["DOORS"], slots, hand, [a, b, u])[-1][-1]
                    assert [
                        trail[i - 1] for i, t in enumerate(trail) if t == W
                    ] == response
                    examples[seed, a, b, u] = (
                        counts,
                        credits,
                        response,
                        total,
                        len(trail) - 1,
                    )
                if (seed, a, b, u) == (355, 32, 35, 0):
                    assert (
                        sum(
                            len(
                                payers(
                                    X["replay"](hand, slots, [u, v], lane)[-1], slots
                                )
                            )
                            >= 3
                            for v in SITES
                        )
                        == 13
                    )
    assert tally["openings"] == 12 and tally["pairs"] == 19
    for key, expected in [
        ("all", (472, 72, 80, 8, 33, 31, 13)),
        ("primary", (11, 2, 5, 0, 1, 1, 0)),
    ]:
        row = tuple(
            tally[key, s]
            for s in (
                "short",
                "blank",
                "single",
                "rival",
                "exact",
                "duplicates",
                "all timings",
            )
        )
        assert row == expected
        print(
            key,
            "short, blank, single, rival, exact, reject both duplicates, all timings:",
            row,
        )
    print(examples)
    return examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
