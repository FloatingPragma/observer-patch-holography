"""Which first-exit counts can a reciprocal rim calibration use?"""

from argparse import ArgumentParser
from collections import Counter, deque
from fractions import Fraction
import gzip
from itertools import combinations, pairwise
import json
from math import gcd, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CYCLE = (231, 233, 235, 231)


def read_window(row, sites, inside, gates, mode):
    words = {int(h): deque(bytes.fromhex(w)) for h, w in row["words"].items()}
    emitted = {int(h): list(v) for h, v in row["starts"].items()}
    credits = {int(h): v for h, v in row["credits"].items()}
    inbound, outbound, used = Counter(), Counter(), Counter()
    trapped = 0
    labelled = {}
    for caller in sorted(gates, reverse=mode == "reverse"):
        for _ in range(3):
            h = caller
            inlet = None
            while True:
                w = words[h].popleft()
                d = w & 7
                assert d < 3
                j = sites[h]["near"][d]
                emitted[h][d] += 1
                if j not in sites:
                    # One of the non-science outward issues went to the absorbing exterior.
                    assert h == caller and h not in inside
                    break
                got = words[j].popleft()
                assert got >> 3 == w >> 3 and got & 7 == 3 + sites[j]["priority"].index(
                    h
                )
                if j in credits:
                    credits[j] += 1
                if h == caller and j in inside:
                    inbound[caller, j] += 1
                    inlet = (caller, j)
                if h in inside:
                    used[h] += 1
                    if j not in inside:
                        outbound[h, j] += 1
                        assert inlet is not None and inlet not in labelled
                        labelled[inlet] = (h, j)
                if j not in inside:
                    break
                if mode == "shutter" and j == 62:
                    trapped += 1
                    break
                h = j
    assert not any(words.values())
    contacts = {(g, h) for g in gates for h in sites[g]["near"] if h in inside}
    assert inbound == Counter({e: 1 for e in contacts})
    assert max(used.values()) <= 3 and all(v == 1 for v in outbound.values())
    missing = sorted([e for e in contacts if (e[1], e[0]) not in outbound])
    assert len(missing) == trapped and bool(trapped) == (mode == "shutter")
    assert all(emitted[g] == [n + 1 for n in row["starts"][str(g)]] for g in gates)
    assert sum(inbound.values()) == sum(outbound.values()) + trapped == 57
    assert mode == "shutter" or used == Counter({h: 3 for h in inside})
    return labelled, dict(
        arrivals=sum(outbound.values()),
        parked=trapped,
        missingMouthContacts=missing,
        internalIssues=sum(used.values()),
    )


def reciprocal_kernel(solver, sites, inside, gates):
    homes = sorted(inside)
    offsets = {h: i for i, h in enumerate(homes)}
    incidence = [[int(g in sites[h]["near"]) for g in gates] for h in homes]
    matrix = [
        [3 * int(h == v) - int(v in sites[h]["near"]) for v in homes] for h in homes
    ]
    assert all(
        matrix[i][j] == matrix[j][i] for i in range(len(homes)) for j in range(i)
    )
    denominator, columns = solver(
        [a + b for a, b in zip(matrix, incidence, strict=True)], len(gates)
    )
    scale = gcd(denominator, *(c for col in columns for c in col))
    period = denominator // scale
    yields = {}
    for g, col in zip(gates, columns, strict=True):
        quota = [c // scale for c in col]
        assert min(quota) > 0
        assert all(
            sum(a * x for a, x in zip(row, quota, strict=True))
            == period * int(g in sites[h]["near"])
            for h, row in zip(homes, matrix, strict=True)
        )
        for j in gates:
            yields[g, j] = sum(
                quota[offsets[h]] for h in sites[j]["near"] if h in inside
            )
        assert sum(yields[g, j] for j in gates) == period * len(
            set(sites[g]["near"]) & inside
        )
    assert all(yields[i, j] == yields[j, i] > 0 for i, j in combinations(gates, 2))
    return period, yields


def run(survey):
    parents = run_path(str(survey / "paired_gain/read.py"))
    _, sites, cuts, gates, *_ = next(
        row for row in parents["survey"]["cases"]() if row[0] == "1500/0/baseline"
    )
    inside = cuts[8][0]
    mouth = {j: sorted(set(sites[j]["near"]) & inside) for j in gates}
    assert len(inside) == 145 and Counter(map(len, mouth.values())) == {1: 23, 2: 17}
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    original = json.loads(gzip.decompress((survey / "books.json.gz").read_bytes()))
    native, tags = {}, {}
    for key, row in records["balanced"].items():
        arm, mask, mode = key.split("/")
        older = original[f"1500/{mask}/{arm}"]
        assert row["reportCredits"] == older["reportCredits"]
        assert all(v == older["startOrdinals"][h] for h, v in row["starts"].items())
        assert all(v == older["startCredits"][h] for h, v in row["credits"].items())
        tags[key], native[key] = read_window(row, sites, inside, gates, mode)
    assert len(native) == 9

    tagged_changes = {}
    for older_key, newer_key in (
        ("annulus/10/open", "annulus/11/open"),
        ("annulus/10/reverse", "annulus/11/reverse"),
        ("baseline/0/open", "baseline/0/reverse"),
        ("annulus/10/open", "annulus/10/reverse"),
        ("annulus/11/open", "annulus/11/reverse"),
    ):
        a, b = tags[older_key], tags[newer_key]
        assert a.keys() == b.keys()
        changes = sorted((c, a[c], b[c]) for c in a if a[c] != b[c])
        tagged_changes[f"{older_key} to {newer_key}"] = dict(
            changedExitContacts=len(changes),
            changedCatcherHomes=sum(j[1] != k[1] for _, j, k in changes),
            first=changes[:1],
        )

    direct = {}
    for key, blocks in records["cycle"].items():
        arm, mask, caller = key.split("/")
        previous = original[f"1500/{mask}/{arm}"]
        # Peripheral receivers absent from the old enrollment keep their change from
        # zero in this comparison. The counts use matched issue/receipt words;
        # no absolute date or ordinal at either peripheral home enters them.
        counter = (
            Counter({int(h): c for h, c in previous["startCredits"].items()}),
            {int(h): v.copy() for h, v in previous["startOrdinals"].items()},
            Counter({int(h): v for h, v in previous["startVersions"].items()}),
        )
        for k, words in enumerate(blocks, 1):
            counts, parked, _ = parents["survey"]["window"](
                sites, inside, gates, int(caller), None, words, counter
            )
            assert parked == 0 and sum(counts) == 48
            direct[arm, int(mask), int(caller), k] = counts
    direct_cycle = {}
    for arm, mask in (("baseline", 0), ("annulus", 10), ("annulus", 11)):
        for which in ((1,), (2,), (1, 2)):
            rates = {
                (i, j): sum(direct[arm, mask, i, k][gates.index(j)] for k in which)
                for i in CYCLE[:-1]
                for j in CYCLE[:-1]
            }
            clockwise = [rates[i, j] for i, j in pairwise(CYCLE)]
            reverse = [rates[j, i] for i, j in pairwise(CYCLE)]
            direct_cycle[f"{arm}/{mask}/{which}"] = [
                clockwise,
                reverse,
                str(Fraction(prod(clockwise), prod(reverse))),
            ]

    # Replay all 70 single-interior-source windows. The physical single-mouth
    # boundary senders themselves also ran twice at five enrolled stations.
    windows = parents["new_rim"]()
    measured_gates, five = parents["aperture"]()
    assert measured_gates == gates
    for h in (91, 207, 229, 187, 231):
        [u] = mouth[h]
        for k in (1, 2):
            assert five["baseline", 0, h, k, "open"] == windows[u, k]
    cycles = {}
    single = [h for h, ports in mouth.items() if len(ports) == 1]
    for blocks in ((1,), (2,), (1, 2)):
        counts = {
            (i, j): sum(windows[mouth[i][0], b][gates.index(j)] for b in blocks)
            for i in single
            for j in single
        }
        fwd = [counts[i, j] for i, j in pairwise(CYCLE)]
        rev = [counts[j, i] for i, j in pairwise(CYCLE)]
        supports = sum(
            bool(counts[i, j]) != bool(counts[j, i]) for i, j in combinations(single, 2)
        )
        cycles[str(blocks)] = dict(
            forward=fwd,
            backward=rev,
            ratio=str(Fraction(prod(fwd), prod(rev))),
            oneWayPairs=supports,
        )
    assert [c["ratio"] for c in cycles.values()] == ["2", "5/6", "15/11"]
    assert [c["oneWayPairs"] for c in cycles.values()] == [31, 23, 43]
    for i in CYCLE[:-1]:
        for k in (1, 2):
            assert direct["baseline", 0, i, k] == windows[mouth[i][0], k]
    assert all(
        direct_cycle[f"{arm}/{mask}/{blocks}"][2] == cycles[str(blocks)]["ratio"]
        for arm, mask in (("baseline", 0), ("annulus", 10), ("annulus", 11))
        for blocks in ((1,), (2,), (1, 2))
    )
    assert not tagged_changes["annulus/10/open to annulus/11/open"][
        "changedExitContacts"
    ]
    reverse_comparison = tagged_changes["annulus/10/reverse to annulus/11/reverse"]
    assert reverse_comparison["changedCatcherHomes"] == 4
    assert reverse_comparison["first"] == [((205, 164), (166, 209), (184, 231))]
    for label, bank in native.items():
        assert bank["parked"] == (3 if label.endswith("/shutter") else 0)
    period, _ = reciprocal_kernel(
        run_path(str(survey / "limit.py"))["solve"], sites, inside, gates
    )
    return dict(
        singleMouthCycle=cycles,
        fullTurnsPerMouthForExactKernel=str(period),
        native=native,
        paidCycle=direct_cycle,
        taggedChanges=tagged_changes,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--survey", type=Path, default=HERE.parents[1])
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(run(args.survey.resolve()), sort_keys=True, indent=2) + "\n"
    out = HERE / "readings.json"
    if args.record:
        out.write_text(data)
    assert out.read_text() == data
    print("Verified the finite reciprocity controls and the exact 40-mouth response.")
