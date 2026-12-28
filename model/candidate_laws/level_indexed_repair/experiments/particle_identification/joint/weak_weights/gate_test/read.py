"""Recover both paid steps and enumerate every fixed local door dictionary."""

from collections import Counter
import gzip
from itertools import permutations, product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parents[1] / "recurring_charge"
reader = runpy.run_path(str(PRIOR / "read.py"))
assay, meter, books, signed = (
    reader[k] for k in ("assay", "meter", "read_books", "signed")
)
G, L, R = 32676889, 32676876, 32676866


def verify_native(data, prior):
    assert len(data["cases"]) == 24 and len(data["rosters"]) == 2
    six = set()
    for p, roster in enumerate(data["rosters"]):
        ref = next(
            row for row in prior["panels"] if row["priority"] == p and not row["gap"]
        )
        assert ref["roster"] == roster
        q, offsets = meter(roster, prior["support"], prior["reporters"])
        assert not q.get(G) and len(offsets) == 85
        for succ, door, resident in product((L, R), range(3), (0, 1)):
            rows = data["cases"][f"{p}/{succ}/{door}/{resident}"]
            blank = assay(rows["blank"]["assay"], roster, offsets)
            dest = roster[str(succ)][0][door]
            for name, prior_key in (
                ("plus", "plus"),
                ("zero", "zero"),
                ("direct", "gate"),
                ("blank", "blank"),
            ):
                row, older = rows[name], ref["cases"][prior_key]
                assert (
                    row["frames"] == older["frames"]
                    and row["grants"] == older["grants"]
                )
                stock = Counter(row["grants"])
                credits = Counter()
                for frame in row["frames"]:
                    _, paid = books(frame, roster)
                    (((v, w, mark), n),) = paid.items()
                    assert n == 1 and mark == 0 and stock == {v: 1}
                    stock = Counter({w: 1})
                    credits[w] += 1
                    assert succ not in (v, w)
                science = name in ("plus", "zero")
                assert credits[G] == int(science) and credits[succ] == 0
                assert len(row["frames"]) == 17 * int(science)
                assert stock == ({} if name == "blank" else {G: 1})
                seen = assay(row["assay"], roster, offsets)
                assert signed(sum(seen.values()) - sum(blank.values())) == int(
                    name == "plus"
                )
                first, second = row["tasks"]
                for attempt, v, w, success in (
                    (first, G, succ, name != "blank"),
                    (second, succ, dest, name != "blank" and resident),
                ):
                    local, paid = books(attempt["books"], roster)
                    if success:
                        assert attempt["status"] == 0 and paid == {(v, w, 0): 1}
                        assert local[v] == [("out", w, 0)] and local[w] == [
                            ("in", v, 0)
                        ]
                        assert credits[v] == (int(science) if v == G else 1)
                        credits[w] += 1
                    else:
                        assert attempt == {"status": 8, "books": {}}
                if resident and science:
                    six.add((roster[str(G)][0].index(succ), door))
            assert (
                rows["plus"]["tasks"]
                == rows["zero"]["tasks"]
                == rows["direct"]["tasks"]
            )
    assert six == set(product((0, 2), range(3)))
    return six


def dictionaries(six):
    sides = list(permutations((-1, 0, 1)))
    histogram = Counter()
    sole = Counter()
    for gate, left, right in product(sides, repeat=3):
        bad = set()
        for g, d in six:
            a, b = gate[g], (left if g == 0 else right)[d]
            if a == b and a:
                bad.add((g, d))
            # Concrete doublet: weight +/-1/2, neutral T3 with no zero
            # eigenvalue. Both orders act on a vector with support on both.
            possible = {-1, 1}
            for operation in (a, b):
                if operation:
                    possible = {
                        operation for initial in possible if initial == -operation
                    }
            assert bool(possible) == ((g, d) not in bad)
        histogram[len(bad)] += 1
        if len(bad) == 1:
            sole[next(iter(bad))] += 1
    assert histogram == {1: 144, 2: 72} and sole == dict.fromkeys(six, 24)
    return histogram


if __name__ == "__main__":
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    with gzip.open(PRIOR / "books.json.gz") as stream:
        prior = json.load(stream)
    histogram = dictionaries(verify_native(data, prior))
    print(
        "96 preparations: full/empty successor and terminal controls; all six two-step tickets confirmed."
    )
    print(
        "216 dictionaries:",
        dict(histogram),
        "with one/two forbidden repeated signs. Deleting any row leaves 24 matches.",
    )
