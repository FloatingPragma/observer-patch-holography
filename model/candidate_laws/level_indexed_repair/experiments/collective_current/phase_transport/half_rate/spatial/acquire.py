"""Place three disjoint paid preparations on the same regular traffic opening."""

from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
ACQ = run_path(str(HERE.parent / "acquire.py"))
RIG = ACQ["LABFILE"]
LAB, PROBE = RIG["LAB"], RIG["PROBE"]
SITES = run_path(str(HERE / "positions.py"))
layout, SETTINGS = SITES["layout"], SITES["SETTINGS"]


def campaign(level, rotation, descending, reverse):
    disc, xy, _, orbits, motors, ruler = layout(level, rotation)
    homes = sorted(set(motors).union(*ruler))
    extra = sorted(
        set().union(*(LAB["discs"]["near"](o[0]) for o in orbits)) - set(homes)
    )
    table = RIG["TABLE"]
    rows = {}
    for setting in SETTINGS:
        bank, coords, _ = PROBE["prepare"](
            ACQ["TEMPLATE"],
            (level, rotation, descending, 0),
            reverse,
            changes=(),
            hands=tuple(tuple(h for h, _ in line) for line in table),
            counts=tuple(n for _, n in table[0]),
        )
        early = []
        for orbit, phase in zip(orbits, setting, strict=True):
            if phase is None:
                continue
            for step in (-2, -1):
                i = (phase + step) % 8
                t = ACQ["PAY"](bank, coords[xy[orbit[i]]])
                assert t and list(map(int, t[:2])) == [
                    disc.sparse(orbit[i]),
                    disc.sparse(orbit[(i + 1) % 8]),
                ]
                early.append(t)
        cut = bank.credit + bank.debit
        bank.advance(reverse=reverse)
        assert bank.settled
        books = {
            str(disc.sparse(h)): bank.words(coords[xy[h]])[cut[coords[xy[h]]] :]
            .tobytes()
            .hex()
            for h in (*homes, *extra)
        }
        rows["/".join("off" if p is None else str(p) for p in setting)] = dict(
            early=early,
            books={str(disc.sparse(h)): books[str(disc.sparse(h))] for h in homes},
            payers={str(disc.sparse(h)): books[str(disc.sparse(h))] for h in extra},
        )
    return rows


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    results = {}
    for level, rotation, descending in product((5, 202), range(3), (False, True)):
        # Reversed local enumeration and the alternative Level 202 collar use
        # the same measured interior. Boundary-sensitive late words may differ.
        for reverse in (False, True):
            results[f"{level}/{rotation}/{int(descending)}/{int(reverse)}"] = campaign(
                level, rotation, descending, reverse
            )
        print(level, rotation, descending, flush=True)
    payer_books = {
        setup: {name: row.pop("payers") for name, row in runs.items()}
        for setup, runs in results.items()
    }
    for filename, data in (("books.json.gz", results), ("payers.json.gz", payer_books)):
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / filename
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as output:
                output.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
