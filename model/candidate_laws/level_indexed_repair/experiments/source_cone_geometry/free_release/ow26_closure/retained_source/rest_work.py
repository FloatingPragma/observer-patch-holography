"""Replace the three-site source after the unchanged ring probe."""

import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "acquire.py"))["RIG"]


def capture(width):
    from continuation import advance_reserved, reserve
    from engine import Settlement

    mesh, loc, _ = RIG["opening"](0, 1, width)
    earlier = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))[
        "collars"
    ][str(width)]
    homes = earlier["targets"][0]
    assert set(homes) == set(RIG["chart"](2))
    priming = [loc(h) for h in earlier["hubs"]]
    bank = reserve(Settlement(mesh).advance(), priming)
    advance_reserved(bank, priming)
    assert bank.settled and not bank.debit.any()

    def admit(start, homes):
        sites = [loc(h) for h in homes]
        child = reserve(start, sites)
        advance_reserved(child, sites)
        assert child.settled
        return child

    def books(b):
        return {
            str(2 * mesh.names[k // 2] + int(k % 2)): b.words(k).tobytes().hex()
            for k in np.flatnonzero(b.credit + b.debit)
        }

    def paid_listener(b):
        return int(b.sent[loc(25), RIG["chart"](25).index(12)])

    loaded = admit(bank, [2, 2, 2])
    standard = admit(loaded, [0])
    empty_end = admit(bank, [0])
    baseline = books(empty_end)
    assert books(loaded) == earlier["rows"]["paid/0"]["source"]
    assert baseline == earlier["rows"]["blank/0"]["cases"]["0"]["flight"]
    assert paid_listener(standard) == 1 and paid_listener(empty_end) == 0
    # Verify the third home's response on spare copies.
    third = homes[2]

    def reply_with_one(parent):
        before = books(parent)
        trial = reserve(parent, [loc(third)])
        advance_reserved(trial, [loc(third)], limit=0)
        while not trial.settled and trial.debit[loc(third)] == parent.debit[loc(third)]:
            trial.advance(limit=1)
        return {
            k: v[len(before.get(k, "")) :]
            for k, v in books(trial).items()
            if v != before.get(k, "")
        }

    original_test = earlier["rows"]["paid/0"]["cases"]["0"]["prices"][str(third)]
    assert original_test == [1, reply_with_one(standard)]
    records = []
    for n in range(4):
        for subset in combinations(homes, n):
            end = admit(empty_end, subset) if subset else empty_end
            reconstructed = bank.stock + end.credit - end.debit
            reconstructed[loc(0)] += 1
            for h in subset:
                reconstructed[loc(h)] += 1
            active = mesh.active.astype(bool)
            assert np.array_equal(end.stock[active], reconstructed[active])
            assert int(end.debit.sum()) == int(end.credit.sum())
            assert int(standard.debit.sum()) == int(standard.credit.sum())
            same = all(
                np.array_equal(getattr(standard, k), getattr(end, k))
                for k in ("stock", "hand", "mask")
            )
            assert same == (n == 3)
            if same:
                assert standard.progress[0] % 2 == end.progress[0] % 2
            challenge = reply_with_one(end)
            assert challenge == (original_test[1] if third in subset else {})
            receipts = books(end)
            assert all(receipts[k].startswith(v) for k, v in baseline.items())
            after = {
                k: v[len(baseline.get(k, "")) :]
                for k, v in receipts.items()
                if v != baseline.get(k, "")
            }
            records.append(
                dict(
                    bids=list(subset),
                    paid_to_12=paid_listener(end),
                    working_registers_match=same,
                    tickets=after,
                    third_home_challenge=challenge,
                )
            )
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing receipt.")
    result = {str(w): capture(w) for w in (1, 2)}
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "rest-work-books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        [
            (len(r["bids"]), r["paid_to_12"], r["working_registers_match"])
            for r in result["1"]
        ]
    )
