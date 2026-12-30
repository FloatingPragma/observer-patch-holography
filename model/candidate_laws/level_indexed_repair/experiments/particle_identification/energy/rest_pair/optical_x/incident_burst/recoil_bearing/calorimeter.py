"""Route the two real output deposits onto one restored work meter at X."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BURST = run_path(str(HERE.parent / "acquire.py"))
X, R, L = (BURST[k] for k in ("X", "R", "L"))
LAB = BURST["LAB"]
pay = BURST["PREV"]["pay"]


def collect(width, sense):
    ids, arms = BURST["G"]["prepare"](width, sense, R)
    original = arms["optical"]
    bank = BURST["fund"](original, ids, [R] * 4)
    paid = [pay(bank, ids, u) for u in (R, R, R, R, X, X)]
    assert paid[-2][1] == R and paid[-1][1] == L
    data = {}
    reference = None
    for parked in ((), (R,), (L,), (R, L)):
        for bidder in ((), (R,), (L,), (R, L)):
            key = "/".join(
                "".join("R" if u == R else "L" for u in group) or "-"
                for group in (parked, bidder)
            )
            b = LAB["reserve"](bank, [ids[u] for u in (R, R, L, L, *bidder, X)])
            custody = []
            for u in parked:
                i = ids[u]
                assert int(b.stock[i]) == 2
                custody.append(
                    [
                        u,
                        int(b.credit[i]),
                        int(b.debit[i]),
                        int(b.stock[i]),
                        int(b.stock[b.a.sink]),
                    ]
                )
                b.stock[i] -= 1
                b.stock[b.a.sink] += 1
            LAB["admit"](b, [ids[u] for u in (R, R, L, L, *bidder)], limit=0)
            # All branches have identical outlets in the original physics exposure.
            challenge = [pay(b, ids, u) for u in (R, R, R, L, L, L, X, X)]
            restored = (
                b.stock[: b.a.sink].tobytes(),
                b.hand.tobytes(),
                int(b.progress[0]) % 2,
            )
            if not parked and not bidder:
                reference = restored
            data[key] = dict(
                custody=custody, jobs=challenge, restored=restored == reference
            )
            assert (restored == reference) == (parked == bidder)
    inputs = {}
    for held in ((), (1,), (2,), (1, 2)):
        for bid in range(3):
            b = LAB["reserve"](
                original, [ids[u] for u in (R, R, R, R, R, R, L, L, *([X] * bid), X)]
            )
            LAB["admit"](b, [ids[R]] * 4, limit=0)
            entries, custody = [], []
            for event in range(4):
                entries.append(pay(b, ids, R))
                ordinal = {0: 1, 3: 2}.get(event)
                if ordinal in held:
                    assert entries[-1][1] == X
                    i = ids[X]
                    custody.append(
                        [
                            X,
                            int(b.credit[i]),
                            int(b.debit[i]),
                            int(b.stock[i]),
                            int(b.stock[b.a.sink]),
                        ]
                    )
                    assert b.stock[i] > 1
                    b.stock[i] -= 1
                    b.stock[b.a.sink] += 1
            LAB["admit"](b, [ids[X]] * bid, limit=0)
            entries.extend(pay(b, ids, X) for _ in range(2))
            LAB["admit"](b, [ids[R], ids[R], ids[L], ids[L]], limit=0)
            challenge = [pay(b, ids, u) for u in (R, R, R, L, L, L, X, X)]
            restored = (
                b.stock[: b.a.sink].tobytes(),
                b.hand.tobytes(),
                int(b.progress[0]) % 2,
            ) == reference
            assert restored == (len(held) == bid)
            key = ("".join(map(str, held)) or "-") + "/" + str(bid)
            inputs[key] = dict(
                custody=custody, paid=entries, jobs=challenge, restored=restored
            )
    return dict(paid=paid, rows=data, inputs=inputs)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {str(s): collect(3, s) for s in (1, -1)}
    assert all(collect(4, s) == data[str(s)] for s in (1, -1))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "calorimeter.json.gz"
    if sys.argv[1:] and not dst.exists():
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print("Reproduced restored two-output work purchases at X.")
