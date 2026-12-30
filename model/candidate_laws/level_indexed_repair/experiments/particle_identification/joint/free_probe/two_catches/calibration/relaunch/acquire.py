"""Read signed arrivals, then issue one ordinary unit at each successive catcher."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
previous = run_path(str(HERE.parents[1] / "acquire.py"))
base = previous["a"]["base"]
P = base["P"]
A, D, F = 32676866, 32676894, 32670739
survey = dict.fromkeys(sorted(base["panel"]), 2)


def acquire(width):
    def read(opening, pay):
        ids = {
            2 * int(h) + k: 2 * i + k
            for i, h in enumerate(opening.a.names)
            for k in (0, 1)
        }
        if not opening.credit[ids[base["X"]]]:
            return {}
        f = ids[F]
        assert opening.stock[f] == opening.debit[f] == opening.credit[f] == 0
        guides = {}
        for orientation in range(3):
            # Mount this guide at an untouched vacancy before admitting either donor.
            fixture = P.reserve(opening, {})
            mounting = opening.a.hand.copy()
            mounting[f] = orientation
            fixture.a = replace(fixture.a, hand=mounting)
            fixture.hand[f] = orientation
            rows = {"survey": pay(fixture, survey, limit=2)[1]}
            _, blank = pay(fixture, {F: 1})
            assert blank == {}
            for donor in (A, D, F):
                caught, issued = pay(fixture, {donor: 1})
                assert caught.stock[f] == 1 and caught.debit[f] == 0
                next_home = F
                bank = caught
                walks = []
                for _ in range(12):
                    bank, fresh = pay(bank, {next_home: 1})
                    assert fresh
                    next_home = previous["landing"](fresh, next_home)
                    walks.append(fresh)
                rows[str(donor)] = {
                    "received": issued,
                    "caught_survey": pay(caught, survey, limit=2)[1],
                    "flights": walks,
                    "final_survey": pay(bank, survey, limit=2)[1],
                    "upstream": pay(caught, {A: 1})[1],
                }
            guides[orientation] = rows
        return guides

    runs = base["acquire"](width, {"blank": {}}, inquiry=read, tail=100)
    return {mode: record["rows"]["blank"][1] for mode, record in runs.items()}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once to create the archive.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Twelve catch-to-catch continuations at each facing agree on both collars.")
