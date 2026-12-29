"""Release the actual separated deposits and individually matched temporal controls."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = (
    HERE.parents[1]
    / "experiments/particle_identification/pair_capture_work/central_source/recurring/separation_work"
)
S = run_path(str(SOURCE / "acquire.py"))
reserve, Meter = S["reserve"], S["Meter"]
mark, words, funding = S["mark"], S["words"], S["funding"]


def paid_pair(bank, path, archived):
    C, B = path[0], path[-1]
    m = Meter(reserve(bank, {u: 16 for u in set(path) | set(S["DONORS"])}))
    for u in S["DONORS"]:
        for _ in range(3):
            m.buy(u)
    assert m.report() == archived["prep"]
    forward = S["walk"](m, path)
    assert forward == archived["split"]
    assert S["close_leg"](m, path, [forward], C, B) == archived["restored"]["close"]
    assert (m.bank.hand == bank.hand).all()
    return m.bank


def lab_control(bank, path, arm):
    C, B = path[0], path[-1]
    # Replace the earlier paired preparation's exterior payments at their true
    # payees. Every working sender in that preparation made a full door turn.
    background = Counter(int(v) for u in S["DONORS"] for v in bank.a.near[u] if v != C)
    background.update(
        int(v) for u in path[:-1] for v in bank.a.near[u] if v not in path
    )
    b = reserve(bank, background + Counter([C, B]))
    admissions = []
    for u, k in sorted(background.items()):
        for _ in range(k):
            admissions.append(funding(b, u))
    initial = {
        "none": [],
        "near": [C],
        "far": [B],
        "double": [C, B],
        "near_first": [C],
        "far_first": [B],
        "at_arrival": [C],
        "after_first_job": [C],
    }[arm]
    for u in initial:
        admissions.append(funding(b, u))
    return b, admissions


def trial(b, path, arm):
    C, B = path[0], path[-1]
    cut = mark(b)
    opening = {"C": int(cut[C]), "B": int(cut[B])}
    first = int(b.credit[B]), int(b.debit[B])
    extra = []
    if arm in ("near_first", "far_first"):
        b.advance()
        assert b.settled
        prior = words(b, cut)
        extra.append(funding(b, B if arm == "near_first" else C))
    elif arm in ("at_arrival", "after_first_job"):
        # Clock qualification lies on B's own book. This arm is enrolled
        # only on the one-contact direct opening.
        field, key = (b.credit, 0) if arm == "at_arrival" else (b.debit, 1)
        while int(field[B]) == first[key]:
            assert not b.settled
            b.advance(limit=1)
        assert int(field[B]) == first[key] + 1
        prior = words(b, cut)
        extra.append(funding(b, B))
    else:
        prior = None
    b.advance()
    assert b.settled
    return dict(opening=opening, books=words(b, cut), prior=prior, extra=extra)


def both_meters(b, path, label):
    calibrated = reserve(b, [412])
    fee = funding(calibrated, 412)
    clocked = trial(calibrated, path, label)
    clocked["clock_grant"] = fee
    original = trial(b, path, label)
    original["prepaid"] = clocked
    return original


def acquire():
    banks, homes = S["PREP"]["openings"]()
    old = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))
    out = {}
    for setting, bank in banks.items():
        for d in (1, 2, 3):
            path = S["CHAIN"][: d + 1]
            pair = paid_pair(bank, path, old[f"{setting}/{d}/pair"])
            pair_state = pair.stock.copy()
            out[f"{setting}/{d}/original"] = both_meters(pair, path, "original")
            cases = ["none", "near", "far", "double", "near_first", "far_first"]
            if setting == "bypass" and d == 1:
                cases += ["at_arrival", "after_first_job"]
            for label in cases:
                b, admissions = lab_control(bank, path, label)
                if label == "double":
                    assert np.array_equal(b.stock, pair_state) and np.array_equal(
                        b.hand, bank.hand
                    )
                out[f"{setting}/{d}/{label}"] = both_meters(b, path, label)
                out[f"{setting}/{d}/{label}"]["admissions"] = admissions
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "books.json.gz"
    if sys.argv[1:] and not p.exists():
        with p.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(p.read_bytes()) == data
    print("88 open-sphere releases and their local reports reproduce.")
