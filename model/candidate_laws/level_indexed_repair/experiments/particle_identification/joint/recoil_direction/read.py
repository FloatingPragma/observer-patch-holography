"""Check the open and directly prepared targets against every paid empty-target control."""

from collections import Counter
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "recurring_charge"
reference = runpy.run_path(str(ORIGINAL / "read.py"))
meter, assay, decode, signed = (
    reference[k] for k in ("meter", "assay", "read_books", "signed")
)
G, L, R = 32676889, 32676876, 32676866


def plain(frames):
    return [
        {u: bytes(b % 8 for b in bytes.fromhex(raw)).hex() for u, raw in f.items()}
        for f in frames
    ]


def advance(frames, roster, balance):
    for f in frames:
        _, paid = decode(f, roster)
        (((u, v, tag), n),) = paid.items()
        assert n == 1
        balance[u] -= 1
        balance[v] += 1
    return {v: n for v, n in balance.items() if n}


def costs(panel, roster, sites, targets):
    out = []
    for attempts, site, target in zip(panel, sites, targets, strict=True):
        for i, t in enumerate(attempts):
            _, paid = decode(t["books"], roster)
            if i < len(attempts) - 1:
                assert t == {"status": 8, "books": {}}
            else:
                (((u, v, _), n),) = paid.items()
                assert u == site and v == target and n == 1 and t["status"] == 0
                out.append(i)
    return out


def check(data, original):
    assert len(data["cases"]) == 16 and len(data["rosters"]) == 2
    counts = Counter()
    for p, beam, k, mark in product(range(2), (L, R), (L, R), range(2)):
        roster = data["rosters"][p]
        prev = next(
            row for row in original["panels"] if row["priority"] == p and not row["gap"]
        )
        assert roster == prev["roster"]
        q, offsets = meter(roster, original["support"], original["reporters"])
        assert len(offsets) == 85 and not q.get(G)
        cases = data["cases"][f"{p}/{beam}/{k}/{mark}"]
        baseline = assay(cases["blank"]["assay"], roster, offsets)
        snapshots = {}
        for name, old_name in (
            ("plus", "plus"),
            ("zero", "zero"),
            ("direct", "gate"),
            ("blank", "blank"),
        ):
            shot, old = cases[name], prev["cases"][old_name]
            flight, work = shot["flight"], shot["interaction"]
            real = name in ("plus", "zero")
            occupied = name != "blank"
            assert plain(flight) == old["frames"]
            assert len(flight) == 17 * int(real) and len(work) == 1 + int(occupied)
            if not mark:
                assert flight == old["frames"]
            held = Counter(old["grants"])
            before = advance(flight, roster, held)
            assert before == ({G: 1} if occupied else {})
            side = assay(shot["assay"], roster, offsets)
            assert signed(sum(side.values()) - sum(baseline.values())) == int(
                name == "plus"
            )
            assert all(str(v) not in f for f in flight for v in (L, R))
            pword, pticket = decode(work[0], roster)
            assert pticket == {(beam, G, 2 * mark): 1}
            assert pword[beam] == [("out", G, 2 * mark)]
            if occupied:
                _, kticket = decode(work[1], roster)
                assert kticket == {(G, k, 3 * mark): 1}
            held[beam] += 1  # One fresh beam grant for both arms.
            after_in = advance(work[:1], roster, held)
            after_out = advance(work[1:], roster, held)
            snapshots[name] = (before, after_in, after_out)
            expected = (
                [[1, 1], [0, 1], [1, 0]] if occupied else [[2, 1], [1, 1], [1, 1]]
            )
            gdoors, kdoors = roster[str(G)][0], roster[str(k)][0]
            k_next = kdoors[(kdoors.index(G) + int(k == beam)) % 3]
            g_next = gdoors[(gdoors.index(k) + int(occupied)) % 3]
            targets = ((k, G), (k, k_next), (g_next, k_next))
            assert [
                costs(v, roster, (G, k), t)
                for v, t in zip(shot["prices"], targets, strict=True)
            ] == expected
            if real and not mark:
                counts["back" if k == beam else "cross"] += 1
        assert (
            cases["direct"]["interaction"]
            == cases["plus"]["interaction"]
            == cases["zero"]["interaction"]
        )
        for name in ("plus", "zero", "direct"):
            for full, empty, site in zip(
                snapshots[name], snapshots["blank"], (G, G, k), strict=True
            ):
                difference = {
                    v: full.get(v, 0) - empty.get(v, 0)
                    for v in full.keys() | empty.keys()
                }
                assert {v: n for v, n in difference.items() if n} == {site: 1}
    assert counts == {"back": 8, "cross": 8}


if __name__ == "__main__":
    with gzip.open(HERE / "books.json.gz") as stream:
        d = json.load(stream)
    with gzip.open(ORIGINAL / "books.json.gz") as stream:
        prior = json.load(stream)
    check(d, prior)
    print("64 preparations. All +/0 flights and task contrasts agree at capture.")
    print(
        "Eight same-bond returns and eight crossed exits in unmarked science. Marked return carries bits 1 and 2."
    )
