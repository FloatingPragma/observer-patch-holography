"""Which source doses can the forty paid first-exit registers distinguish?"""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def pivots(rows):
    """Exact elimination; pivot columns certify rank over the rationals."""
    matrix = [list(map(Q, row)) for row in rows]
    columns = []
    for j in range(len(matrix[0])):
        k = len(columns)
        next_row = next((i for i in range(k, len(matrix)) if matrix[i][j]), None)
        if next_row is None:
            continue
        matrix[k], matrix[next_row] = matrix[next_row], matrix[k]
        pivot = matrix[k][j]
        for i in range(k + 1, len(matrix)):
            factor = matrix[i][j] / pivot
            if factor:
                matrix[i] = [
                    a - factor * b for a, b in zip(matrix[i], matrix[k], strict=True)
                ]
        columns.append(j)
        if len(columns) == len(matrix):
            break
    return columns


def response(sites, cuts, gates, solver):
    homes = sorted(cuts[8][0])
    shells = [sorted(cuts[j][0] - (cuts[j - 1][0] if j else set())) for j in range(9)]
    degree = {h: k for k, shell in enumerate(shells) for h in shell}
    index = {h: i for i, h in enumerate(homes)}
    L = [[3 * int(h == v) - int(v in sites[h]["near"]) for v in homes] for h in homes]
    B = [[int(v in sites[h]["near"]) for v in gates] for h in homes]
    assert all(L[i][j] == L[j][i] for i in range(len(homes)) for j in range(i))
    assert len(homes) == 145 and len(gates) == 40 and sum(map(sum, B)) == 57
    det, columns = solver([a + b for a, b in zip(L, B, strict=True)], len(gates))
    assert det > 0
    # Each column is det times the harmonic value with only the named gate at one.
    for g, col in zip(gates, columns, strict=True):
        for i, h in enumerate(homes):
            assert 3 * col[i] - sum(
                col[index[v]] for v in sites[h]["near"] if v in index
            ) == det * int(g in sites[h]["near"])
    assert all(sum(z[i] for z in columns) == det for i in range(len(homes)))
    assert len(pivots(B)) == 35
    shellprofiles = [
        [sum(z[index[h]] for h in shell) for shell in shells] for z in columns
    ]
    # Dividing shell-density columns by their sizes gives unit-total source columns.
    assert all(z[1] == 3 * z[0] and z[2] == 6 * z[0] for z in shellprofiles)
    identifiable = pivots(shellprofiles)
    assert identifiable == [0, 3, 4, 5, 6, 7, 8] and list(map(len, shells)) == [
        1,
        3,
        6,
        10,
        15,
        20,
        25,
        30,
        35,
    ]
    chosen = pivots(list(zip(*shellprofiles)))
    assert [gates[j] for j in chosen] == [45, 47, 91, 93, 153, 155, 203]
    # A shell-constant linear functional of arbitrary loads is harmonic at
    # every home strictly inside shell 8; the outward neighbours force flatness.
    for k in range(8):
        assert all(v in index for h in shells[k] for v in sites[h]["near"])
        assert any(degree[v] == k + 1 for h in shells[k] for v in sites[h]["near"])
        assert all(abs(degree[v] - k) <= 1 for h in shells[k] for v in sites[h]["near"])
    assert len(pivots([[z[index[4]], z[index[43]]] for z in columns])) == 2
    return homes, index, det, columns, [gates[j] for j in chosen]


def detector(topology, sites, gates):
    homes, index, det, columns, _ = topology
    tests = [(g,) for g in gates]
    tests.append(
        tuple(
            g for g, z in zip(gates, columns, strict=True) if z[index[4]] > z[index[43]]
        )
    )
    enrolled = []
    for subset in tests:
        active = set(subset)
        potential = {
            h: sum(z[i] for g, z in zip(gates, columns, strict=True) if g in active)
            for i, h in enumerate(homes)
        }
        potential.update({g: det * int(g in active) for g in gates})
        drift = Q(
            sum(
                max(abs(potential[v] - potential[h]) for v in sites[h]["near"])
                for h in homes
            ),
            det,
        )
        p, q = (Q(potential[h], det) for h in (4, 43))
        if p != q:
            enrolled.append((floor(2 * drift / abs(q - p)) + 1, subset, p, q, drift))
    n, subset, p, q, d = min(enrolled)
    assert (n, subset) == (21, (95,)) and p < q
    assert 20 * (q - p) <= 2 * d < 21 * (q - p)
    return p, q, d


def counts48(survey, root, gate):
    archive = json.loads(gzip.decompress((root / "books.json.gz").read_bytes()))
    out = {h: {n: Counter() for n in (21, 48, 96)} for h in (4, 43)}
    for key, sites, cuts, gates, *_ in survey["cases"]():
        if key not in archive:
            continue
        row = archive[key]
        for h in (4, 43):
            sync = (
                {int(k): v for k, v in row["startCredits"].items()},
                {int(k): list(v) for k, v in row["startOrdinals"].items()},
                {int(k): v for k, v in row["startVersions"].items()},
            )
            series = []
            for block in row["calls"][f"{h}/open"]:
                receipts = {}

                def take(i, t, clock):
                    if t[3] in gates:
                        assert i not in receipts
                        receipts[i] = t[3]

                nums, stopped, _ = survey["window"](
                    sites, cuts[8][0], gates, h, None, block, sync, observe=take
                )
                assert not stopped and sum(nums) == len(receipts) == 48
                series.extend(receipts[i] for i in range(48))
            for n in (21, 48, 96):
                out[h][n][series[:n].count(gate)] += 1
    assert out == {
        4: {21: {0: 16, 1: 16}, 48: {1: 16, 2: 16}, 96: {3: 32}},
        43: {21: {4: 32}, 48: {9: 32}, 96: {18: 16, 19: 16}},
    }
    return out


def read(root):
    lim = run_path(str(root / "limit.py"))
    survey = lim["survey"]
    _, sites, cuts, gates, *_ = next(
        row for row in survey["cases"]() if row[0] == "1500/0/baseline"
    )
    topology = response(sites, cuts, gates, lim["solve"])
    p, q, d = detector(topology, sites, gates)
    seen = counts48(survey, root, 95)
    first_integer = next(n for n in range(1, 22) if floor(n * p + d) < ceil(n * q - d))
    assert first_integer == 19
    limits = {}
    for n in (21, 48, 96):
        limits[n] = {
            h: [max(0, ceil(n * x - d)), min(n, floor(n * x + d))]
            for h, x in ((4, p), (43, q))
        }
        for h in (4, 43):
            assert all(limits[n][h][0] <= obs <= limits[n][h][1] for obs in seen[h][n])
    native = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    mix = {}
    for m, result in native.items():
        arms = result["arms"]
        mix[m] = {}
        for label, rec in arms.items():
            tapes = {int(h): bytes.fromhex(w) for h, w in rec["terminalWords"].items()}
            assert all(
                h in gates
                and all(
                    (b & 7) in (3, 4, 5)
                    and sites[h]["priority"][(b & 7) - 3] in cuts[8][0]
                    for b in w
                )
                for h, w in tapes.items()
            )
            total = sum(map(len, tapes.values()))
            assert total == sum(rec["doses"].values())
            z = len(tapes.get(95, b""))
            (start, v0, a), (end, v1, b) = rec["receiver95Marks"]
            assert start + z == end and v0 + z == v1 and (a, b) == (1, 2)
            if label.startswith("mixed"):
                # Infer using only the measured total and the distant catcher count.
                lo = max(0, ceil((z - total * p - d) / (q - p)))
                hi = min(total, floor((z - total * p + d) / (q - p)))
                assert (
                    total == 96
                    and z == 11
                    and 0 < lo <= rec["doses"]["43"] <= hi < total
                )
                mix[m][label] = dict(count=z, total=total, admissible43=[lo, hi])
        for a, b in (
            ("threeCentral", "threeAcrossFirst"),
            ("sixCentral", "sixAcrossSecond"),
        ):
            assert arms[a]["terminalWords"] == arms[b]["terminalWords"]
        grouped = arms["mixedBlocked"]["terminalWords"]
        alternating = arms["mixedAlternating"]["terminalWords"]
        assert {h: len(w) for h, w in grouped.items()} == {
            h: len(w) for h, w in alternating.items()
        }
        mix[m]["differentLocalWords"] = sorted(
            int(h) for h in grouped if grouped[h] != alternating[h]
        )
    return dict(
        siteMapRank=35,
        siteNullity=110,
        uniformShellRank=7,
        radialWitnessReceivers=topology[-1],
        potentialAt4=str(p),
        potentialAt43=str(q),
        residualBound=str(d),
        firstStrictRealSeparation=21,
        firstDisjointIntegerIntervals=first_integer,
        pureCountBounds=limits,
        heldCounts=seen,
        independentMixtures=mix,
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--survey", type=Path)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Enable assertions")
    raw = (
        json.dumps(read(args.survey or HERE.parents[2]), indent=2, sort_keys=True)
        + "\n"
    )
    file = HERE / "readings.json"
    if args.record:
        file.write_text(raw)
    assert raw == file.read_text()
    print(
        "Verified the exact source ranks, held 95 counts, mixed dose bounds and three/six-unit shell controls."
    )
