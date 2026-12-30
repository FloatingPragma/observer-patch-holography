"""Compare M's pairs of last-hop directions with the surveyed station pairs."""

from itertools import combinations
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "read.py"))
OPT = SURVEY["OPT"]
load = SURVEY["load"]


def separation(square, vertex, a, b):
    if a == b:
        return 0.0
    ma, mb, ab = (
        square[tuple(sorted(pair))] for pair in ((vertex, a), (vertex, b), (a, b))
    )
    product = (ma + mb - ab) / 2
    norm = ma * mb
    assert product**2 < norm
    return degrees(acos(float(product) / sqrt(float(norm))))


def check(dose):
    books = load(HERE.parent / f"range-{dose}.json.gz")
    base = load(HERE.parents[3] / "held.json.gz")
    product = load(HERE.parents[5] / "books.json.gz")
    measure = OPT["R"]["H"]
    panel = load(measure["JOBS"] / "jobs.json.gz")["5"]
    vertices = base["vertices"]
    z, left, m, right = vertices
    roster = base["roster"]
    tips = roster[str(m)]["incoming"]
    observations = {}
    for name, gates in books["samples"].items():
        bits = tuple(
            measure["read_specimen"](name, product["specimens"][name]["report"], panel)[
                0
            ]
        )
        for gate, cut in gates.items():
            _, _, _, ds = SURVEY["survey"](cut, vertices, roster, dose)
            events = [b for b in bytes.fromhex(cut["prefix"][str(m)]) if b % 8 >= 3]
            got = [
                next(tips[b % 8 - 3] for b in events if b // 8 & mask)
                for mask in (2, 4, 8)
            ]
            pairs = []
            for i, j in combinations(range(3), 2):
                sources = (z, left, right)
                reference = separation(ds, m, sources[i], sources[j])
                apparent = separation(ds, m, got[i], got[j])
                pairs.append((reference, apparent))
            key = (bits, int(gate))
            if key in observations:
                assert observations[key] == pairs
            observations[key] = pairs
    assert len(observations) == 12
    refs = {row[2][0] for row in observations.values()}
    assert len(refs) == 1
    reference = refs.pop()
    for gate in (2, 40, 43):
        rows = []
        for word in ((0, 0), (0, 1), (1, 0), (1, 1)):
            pairs = observations[word, gate]
            ref, apparent = pairs[2]
            lr_bound = abs(ref - apparent) / 2
            any_bound = max(abs(a - b) for a, b in pairs) / 2
            assert any_bound + 1e-12 >= lr_bound
            if gate == 2 or (gate == 40 and word == (1, 1)):
                assert apparent == 0 and lr_bound == reference / 2
            rows.append(
                (word, round(apparent, 2), round(lr_bound, 2), round(any_bound, 2))
            )
        print(
            dose,
            gate,
            "L–R reference",
            round(reference, 2),
            "apparent, pair and three-station bounds",
            rows,
        )
    # A static pair of unknown reference directions has one separation.
    # If each direction is accurate to e, two apparent separations differ by at most 4e.
    for word in ((0, 0), (0, 1), (1, 0), (1, 1)):
        angles = [observations[word, gate][2][1] for gate in (2, 40, 43)]
        lower = (max(angles) - min(angles)) / 4
        assert lower > 18.6
        print(dose, word, "static pair, one-reading minimum error", round(lower, 2))
    return reference, observations


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for dose in (96, 48):
        check(dose)
