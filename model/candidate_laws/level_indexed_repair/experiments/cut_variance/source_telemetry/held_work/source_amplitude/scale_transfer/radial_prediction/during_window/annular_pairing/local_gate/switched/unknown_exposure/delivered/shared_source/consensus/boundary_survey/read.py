"""Reconstruct independent journeys from tickets; evaluate the registered 32 area/volume comparisons."""

import argparse
from collections import Counter, deque
from fractions import Fraction as F
from itertools import combinations
import gzip
import json
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
cases = run_path(str(HERE.parents[3] / "cases.py"))["cases"]
RARE = {0, 1, 4, 5}
DOSE = 48
PRECISION = 10**15


def choose(sites, region, gates):
    usable = [h for h in gates if sum(k in region for k in sites[h]["near"]) == 1]
    selected = [min(usable)]
    while len(selected) < 5:
        pending = deque(selected)
        dist = dict.fromkeys(selected, 0)
        while pending:
            u = pending.popleft()
            for v in sites[u]["near"]:
                if v in (region | set(gates)) and v not in dist:
                    dist[v] = dist[u] + 1
                    pending.append(v)
        selected.append(max(usable, key=lambda h: (dist[h], -h)))
    assert selected == [91, 207, 229, 187, 231]
    return selected


def window(sites, region, gates, caller, shutter, encoded, counters, *, observe=None):
    words = {int(h): deque(bytes.fromhex(w)) for h, w in encoded.items()}
    credits, sends, versions = counters
    from_inside = Counter()
    caught = Counter()
    launches = 0
    first = None
    last = None
    first_inward = None
    first_exit = None
    for issue in range(DOSE * (1 if caller in region else 3)):
        h = caller
        while True:
            debit = words[h].popleft()
            slot = debit & 7
            assert slot < 3
            v = sites[h]["near"][slot]
            if v not in sites:
                # The absorbing exterior boundary makes no journal. This outward
                # funding debit never launched a pulse into the surveyed region.
                assert h == caller == 229 and v == 6452 and shutter is None
                sends[h][slot] += 1
                versions[h] += 1
                break
            receipt = words[v].popleft()
            assert (receipt & 7) == 3 + sites[v]["priority"].index(h) and (
                receipt >> 3
            ) == (debit >> 3)
            sends[h][slot] += 1
            credits[v] += 1
            versions[h] += 1
            versions[v] += 1
            ticket = [h, slot, sends[h][slot], v, credits[v]]
            if observe is not None:
                observe(issue, tuple(ticket), credits[h])
            if first is None:
                first = ticket
            last = ticket
            if h == caller and caller not in region and v in region:
                launches += 1
                if first_inward is None:
                    first_inward = ticket
            if h in region and v not in region:
                assert v in gates
                from_inside[v] += 1
                if first_exit is None:
                    first_exit = ticket
            if v not in region or v == shutter:
                if v == shutter:
                    caught[v] += 1
                break
            h = v
    if caller in region:
        launches = DOSE
    assert launches == DOSE and sum(from_inside.values()) + caught.total() == DOSE
    assert all(not queue for queue in words.values())
    return (
        [from_inside[g] for g in gates],
        caught.total(),
        dict(first=first, last=last, firstInward=first_inward, firstExit=first_exit),
    )


def determinant(matrix):
    if len(matrix) == 1:
        return matrix[0][0]
    return sum(
        (-1) ** j * x * determinant([r[:j] + r[j + 1 :] for r in matrix[1:]])
        for j, x in enumerate(matrix[0])
    )


def gram(points):
    differences = [
        [v - a for a, v in zip(points[0], p, strict=True)] for p in points[1:]
    ]
    return determinant(
        [
            [sum(a * b for a, b in zip(u, v, strict=True)) for v in differences]
            for u in differences
        ]
    )


def root_interval(n, divisor):
    k = isqrt(n * PRECISION**2)
    den = PRECISION * divisor
    return F(k, den), F(k + int(k * k != n * PRECISION**2), den)


def shape(vectors, dose):
    tetra = vectors[:4]
    face = [gram(face) for face in combinations(tetra, 3)]
    areas = [root_interval(x, 2 * dose**2) for x in face]
    det = gram(tetra)
    assert all(x > 0 for x in face) and det > 0
    residual = [F(gram([*tetra, p]), det * dose * dose) for p in vectors[4:]]
    assert all(x >= 0 for x in residual)
    return dict(
        area=tuple(map(sum, zip(*areas, strict=True))),
        volume=root_interval(det, 6 * dose**3),
        residual=residual,
        faceGram=face,
        tetraGram=det,
    )


def contrast(group, observable):
    def avg(indices, side):
        return sum(group[m][observable][side] for m in indices) / len(indices)

    common = set(range(16)) - RARE
    return avg(RARE, 0) - avg(common, 1), avg(RARE, 1) - avg(common, 0)


def fmt(interval):
    # Directed decimal endpoints enclose the exact radical expressions.
    scale = 10**14
    lo, hi = interval
    return [(lo * scale).__floor__() / scale, (hi * scale).__ceil__() / scale]


def ratio(n, d):
    if d[0] <= 0 <= d[1]:
        return None
    values = [x / y for x in n for y in d]
    return min(values), max(values)


def evaluate():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        archive = json.load(f)
    source = run_path(str(HERE.parent / "read.py"))["source"]
    with gzip.open(HERE.parents[2] / "reports.json.gz", "rt") as f:
        reports = json.load(f)
    result = {}
    groups = {}
    complete_tables = {}
    example = {}
    topology = None
    for key, sites, cuts, gates, prior, opening, raw in cases():
        if key not in archive:
            continue
        arm = key.split("/")[2]
        mask = int(key.split("/")[1])
        row = archive[key]
        region = cuts[8][0]
        measured_topology = (
            tuple(gates),
            tuple((h, tuple(sites[h]["near"])) for h in sorted(set(gates) | region)),
        )
        if topology is None:
            topology = measured_topology
        assert measured_topology == topology
        anchors = choose(sites, region, gates)
        assert row["reportCredits"] == reports[key]["before"]["receiverCredits"]
        assert len(gates) == 40 and 4 in region and 43 in region
        actual = source["reader"]["after_source"](
            opening, source["reader"]["book"](raw["early"])
        )
        actual = source["reader"]["after_source"](
            actual, source["reader"]["book"](reports[key]["before"]["words"])
        )
        for home in row["startCredits"]:
            h = int(home)
            if h not in actual:
                assert h == 6452 and all(
                    row[name][home] == zero
                    for name, zero in (
                        ("startCredits", 0),
                        ("startVersions", 0),
                        ("startOrdinals", [0, 0, 0]),
                    )
                )
                continue
            assert row["startCredits"][home] == actual[h]["credit"]
            assert (
                row["startVersions"][home] == actual[h]["debit"] + actual[h]["credit"]
            )
            assert row["startOrdinals"][home] == actual[h]["sent"]
        all_vectors = {48: [], 96: []}
        for h in (*anchors, 4, 43):
            for shutter in [None, 62] if h == 91 else [None]:
                counters = (
                    {int(k): v for k, v in row["startCredits"].items()},
                    {int(k): v.copy() for k, v in row["startOrdinals"].items()},
                    {int(k): v for k, v in row["startVersions"].items()},
                )
                total = [0] * len(gates)
                for i, word in enumerate(
                    row["calls"][f"{h}/{shutter if shutter else 'open'}"], 1
                ):
                    vec, captured, tickets = window(
                        sites, region, gates, h, shutter, word, counters
                    )
                    if shutter:
                        assert captured == DOSE and not any(vec)
                    else:
                        assert not captured
                        total = [a + b for a, b in zip(total, vec, strict=True)]
                        all_vectors[i * DOSE].append(total.copy())
                    if key == "1500/0/baseline" and h == 91 and i == 1 and not shutter:
                        example = dict(**tickets, exitCounts=vec)
        complete_tables[arm, mask] = tuple(
            tuple(tuple(row) for row in all_vectors[n]) for n in (48, 96)
        )
        for n, vectors in all_vectors.items():
            groups.setdefault((n, arm), {})[mask] = shape(vectors, n)
    assert (
        len(archive) == 32
        and len(groups) == 4
        and all(len(v) == 16 for v in groups.values())
    )
    for n in [48, 96]:
        by_arm = {}
        contrasts = {}
        for arm in ("baseline", "annulus"):
            group = groups[n, arm]
            contrasts[arm] = {k: contrast(group, k) for k in ("area", "volume")}
            by_arm[arm] = dict(
                contrasts={k: fmt(v) for k, v in contrasts[arm].items()},
                minimumSquaredOffPlane={
                    str(h): str(min(r["residual"][i] for r in group.values()))
                    for i, h in enumerate((231, 4, 43))
                },
                rareCommonEqualTetraVolumePairs=[
                    [r, c]
                    for r in sorted(RARE)
                    for c in sorted(set(group) - RARE)
                    if group[r]["tetraGram"] == group[c]["tetraGram"]
                ],
                radicands={
                    str(k): [v["faceGram"], v["tetraGram"]] for k, v in group.items()
                },
            )
        ratios = {
            k: ratio(contrasts["annulus"][k], contrasts["baseline"][k])
            for k in ("area", "volume")
        }
        result[str(n)] = {
            "arms": by_arm,
            "slopeRatios": {k: fmt(v) if v else None for k, v in ratios.items()},
        }
    cells = {}
    for mask in range(16):
        signature = tuple(complete_tables[arm, mask] for arm in ("baseline", "annulus"))
        cells.setdefault(signature, []).append(mask)
    identical = [
        (r, c)
        for group in cells.values()
        for r in group
        if r in RARE
        for c in group
        if c not in RARE
    ]
    return dict(
        firstWindow=example,
        doses=result,
        fullResponseClasses=list(cells.values()),
        equalGeometryPairs=identical,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = evaluate()
    text = json.dumps(result, sort_keys=True, indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(text)
    assert dest.read_text() == text
    for dose, r in result["doses"].items():
        print(dose, {a: v["contrasts"] for a, v in r["arms"].items()}, r["slopeRatios"])
