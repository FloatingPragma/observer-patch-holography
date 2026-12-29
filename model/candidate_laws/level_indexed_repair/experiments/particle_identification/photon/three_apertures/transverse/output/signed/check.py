"""Apply the published three-door field reader to the paid, six-mouth flight."""

import gzip
import json
from fractions import Fraction
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
LAWS = next(p for p in HERE.parents if p.name == "candidate_laws")
SOLVER = runpy.run_path(str(LAWS / "signed_returns/replay.py"))
NATIVE = runpy.run_path(str(HERE.parents[3] / "resonance/inquiry/read.py"))


def streams(raw, near):
    books = {int(u): bytes.fromhex(word) for u, word in raw.items()}
    slots = {u: sorted(v for v in near[u] if v // 2 % 257 != 139) for u in books}
    return books, SOLVER["locations"](near, slots, books)


def run():
    with gzip.open(HERE.parent / "books.json.gz", "rt") as archive:
        data = json.load(archive)
    roster = data["rosters"]
    near = {int(u): sides for u, sides in roster.items()}
    for sector, sense, flight in product(range(6), (-1, 1), (0, 1)):
        key = f"{sector}/{sense}/{flight}"
        for stage in ("capture", "query"):
            raw = data[stage][key]
            NATIVE["book"](raw, roster)
            books, index = streams(raw, near)
            # A present zero and an absent report are distinct on this reader.
            remote = SOLVER["solve"](near, books, index, {1940: 1})
            if stage == "capture":
                assert books[160] == bytes([4])
                assert books[417] == (bytes([4, 2]) if flight else bytes([2]))
                assert all(u % 2 == 0 for u, _, _ in remote)
                assert (417, 160, 1) not in remote
                if flight:
                    assert remote[1940, 2035, 1][2] == 1
                continue
            received = sorted(
                (tick, u, q)
                for (u, v, _), (_, tick, q) in remote.items()
                if v == 160 and tick <= 51
            )
            assert len(received) in (12, 13) and all(q == 0 for _, _, q in received)
            # Switch the sign of a nearer author on these exact payment histories.
            for sign in (-1, 1):
                local = SOLVER["solve"](near, books, index, {320: sign})
                first = min(
                    (tick, q)
                    for (u, v, _), (_, tick, q) in local.items()
                    if (u, v) == (417, 160)
                )
                assert first == (12 if flight else 10, Fraction(-sign, 3))
    print("Credit 1: twelve remote flights and twelve local substitutes, all blank.")
    print("Through credit 51: remote pulse gives zero on every completed report at 160.")
    print("The local sign at 320 gives minus one third of its value on credit 12 or 10.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the replay.")
    run()
