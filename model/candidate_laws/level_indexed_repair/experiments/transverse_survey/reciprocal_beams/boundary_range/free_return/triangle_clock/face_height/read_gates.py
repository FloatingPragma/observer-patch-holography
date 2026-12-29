"""Read the held seven-terminal surveys and test their spatial interpretation."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRIANGLE = HERE.parent
FREE = TRIANGLE.parent
RANGE = FREE.parent
free = run_path(str(FREE / "read.py"))
beam = run_path(str(RANGE / "read_range.py"))
GATES = beam["GATES"]
FACE = (13, 47, 51)
PEAKS = (9, 11)


def prefix(mask, flights):
    initial = free["site_books"](1503, mask)
    reader = free["Reader"](initial)
    bits = [initial[h]["debit"] - initial[h]["credit"] - 3 for h in (0, 2, 4, 6)]
    assert all(bit in (0, 1) for bit in bits) and len(flights) == 64
    counts = []
    for index, raw in enumerate(flights, 1):
        path, legs = reader.read(raw, 47)
        assert path[-1] not in initial and legs[-1][2] is None
        if index in (7, 14, 43):
            counts.append(sum(w & 7 >= 3 for w in beam["book"](raw)[47]))
    a, b, c = counts
    decoded = (2 - a // 3 - int(c % 3 == 0), 2 - int(b == 0) - int(c >= 3))
    assert decoded == (sum(bits[2:]), sum(bits[:2]))
    return reader.sites, dict(creditsAt47=counts, sourceCounts=decoded)


def read_arm(sites, arm, order):
    assert arm["order"] == list(order)
    columns = arm["columns"]
    assert set(columns) == set(map(str, GATES))
    inward = {f"open/{h}": col["words"] for h, col in columns.items()}
    counts = beam["observed_counts"](sites, inward)
    first_hits = {}
    for h in order:
        col = columns[str(h)]
        assert col["versions"] == [
            sites[g]["credit"] + sites[g]["debit"] for g in GATES
        ]
        paths, tickets = beam["one_column"](sites, col["words"], h, False)
        ends = [path[-1] for path in paths]
        assert Counter(ends) == dict(zip(GATES, counts[GATES.index(h)], strict=True))
        if h in FACE:
            first = next(i for i, end in enumerate(ends) if end in PEAKS)
            assert ends[: first + 1].count(9) != ends[: first + 1].count(11)
            first_hits[h] = dict(
                shots=first + 1, receiver=ends[first], tickets=tickets[first]
            )
        sites = beam["after_source"](sites, beam["book"](col["words"]))
    return counts, beam["terminal_distance"](counts), first_hits


def euclidean_control(matrix):
    # Integer spatial coordinates in units of 1/13. Test the other 20
    # pairs on exactly the same label-to-distance map as the failing one.
    coords = {
        9: (-5, 0, 0),
        11: (5, 0, 0),
        47: (0, -5, 50),
        51: (0, 5, 50),
        6: (0, 0, 12),
        13: (0, 0, 25),
        28: (0, 0, 38),
    }
    expected = {2: 100, 3: 169, 4: 650, 5: 1469, 6: 2550}
    misses = []
    for i, j in combinations(range(len(GATES)), 2):
        a, b = GATES[i], GATES[j]
        sq = sum((u - v) ** 2 for u, v in zip(coords[a], coords[b], strict=True))
        label = matrix[i][j]
        if sq != expected[label]:
            misses.append([a, b, label, sq, expected[label]])
    assert misses == [[6, 28, 4, 676, 650]]
    return dict(
        coordinatesInThirteenths=coords,
        squaredDistancesIn169ths=expected,
        failedPair=misses[0],
    )


def shortening_bound():
    area = run_path(str(TRIANGLE / "max_area.py"))
    records = free["load"](TRIANGLE / "triangle-readings.json.gz")
    cert = json.loads((TRIANGLE / "area-certificates.json").read_text())
    pairs = json.loads((TRIANGLE / "ranging/source_pair/pairs.json").read_text())[
        "pairs"
    ]["1503"]
    caps = {}
    for pair in pairs:
        if pair["evenWord"] != pair["oddWord"]:
            assert (pair["even"], pair["odd"]) == (10, 11)
            continue
        odd = pair["odd"]
        k = f"1503/{odd}"
        rows = area["inequalities"](records[k]["jointPerimeter"])
        _, hi = area["enclose"](rows, cert[k + "/jointPerimeter"])
        caps[odd] = Q(hi, 10**9)
    assert len(caps) == 7
    upper_sqrt3 = Q(1732050808, 10**9)
    assert upper_sqrt3**2 > 3
    total = sum(caps.values())
    minimum = 5 / (16 * upper_sqrt3 * total)
    return dict(
        oddAreaCaps={k: str(v) for k, v in caps.items()},
        sumCaps=str(total),
        sqrt3Upper=str(upper_sqrt3),
        conservativeMinimumFraction=str(minimum),
    )


def read():
    archive = free["load"](HERE / "gate-books.json.gz")
    previous = free["load"](FREE / "held-books.json.gz")
    training = json.loads((RANGE / "readings.json").read_text())
    assert set(archive) == {str(i) for i in range(16)} | {"0/reverse", "11/reverse"}
    sources, short, earliest = {}, {}, {}
    for mask in range(16):
        sites, sources[mask] = prefix(mask, previous[f"1503/{mask}"]["flights"])
        for reverse in (False, True) if mask in (0, 11) else (False,):
            key = str(mask) + ("/reverse" if reverse else "")
            order = GATES[::-1] if reverse else GATES
            counts, matrix, hits = read_arm(sites, archive[key], order)
            assert (
                counts == training["openCounts"]
                and matrix == training["responseDistance"]
            )
            short[key] = {h: [r["shots"], r["receiver"]] for h, r in hits.items()}
            if key == "0":
                earliest = hits
    return dict(
        opening=1503,
        freeGrantsPerPreparation=64,
        sources=sources,
        gates=GATES,
        columns=7 * len(archive),
        inwardShots=144 * 7 * len(archive),
        counts=counts,
        responseDistance=matrix,
        firstShortExposure=short,
        firstTicketsPlacementZero=earliest,
        euclideanControl=euclidean_control(matrix),
        conditionalShortening=shortening_bound(),
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opt = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    result = json.dumps(read(), indent=2) + "\n"
    dest = HERE / "gate-readings.json"
    if opt.record:
        dest.write_text(result)
    assert dest.read_text() == result
    print(
        "Held tickets, counts, distance classes, spatial control and shortening bound verified."
    )
