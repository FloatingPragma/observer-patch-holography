"""Read direct echoes, their elapsed ordering, and allocation of that time to transit."""

from collections import Counter
from fractions import Fraction as F
from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
GEOM = run_path(str(HERE.parent / "read.py"))
BOOKS = run_path(str(HERE.parent / "two_job_clocks/local_probe/read.py"))["OPT"][
    "books"
]


def load(path):
    with gzip.open(path) as stream:
        return json.load(stream)


def shots(row, arm, chart):
    _, p, y, f, o = row["landmarks"]
    readings = {}
    for name, raw in arm["shots"].items():
        events, tickets, prev = BOOKS(raw["prior"], raw["words"], chart)
        order = list(TopologicalSorter(prev).static_order())
        assert set(order) == set(events)
        forward = {u: set() for u in order}
        for v, predecessors in prev.items():
            for u in predecessors:
                forward[u].add(v)

        def edge(a, b):
            return sorted((u, v) for u, v in tickets.items() if (u[0], v[0]) == (a, b))

        marks = [v[1] for u, v in edge(p, y)]
        assert len(marks) == 14
        fired = 6 if name == "late" else 2
        anchors = {j: F(i) for i, j in enumerate(marks)}
        for i, (a, b) in enumerate(zip(marks, marks[1:])):
            for j in range(a + 1, b):
                anchors[j] = F(i) + F(j - a, b - a)
        times = {}
        for d, letter in ((f, "F"), (o, "O")):
            ((u, arrived),) = edge(y, d)
            assert u[1] in anchors and sum(m < u[1] for m in marks) == fired
            echo = edge(d, y)
            mirrored = name in ("both", "late", letter)
            assert len(echo) == int(mirrored)
            assert prev[arrived] == {u}
            if mirrored:
                ((paid, v),) = echo
                assert forward[arrived] == {paid} and prev[paid] == {arrived}
                assert forward[paid] == {v} and v[1] in anchors
                assert sum(u[1] < m < v[1] for m in marks) == 1
                assert anchors[v[1]] - anchors[u[1]] > F(1, 16)
                times[letter] = (u[1], v[1])
            else:
                assert not forward[arrived]

        def relative(pair):
            if len(pair) != 2:
                return None
            a, b = pair["F"]
            c, d = pair["O"]
            if a < c < d < b:
                return "F"
            if c < a < b < d:
                return "O"
            return "undetermined"

        readings[name] = (relative(times), times)
    stated = readings["both"][0]
    assert readings["late"][0] == stated
    return stated, readings


def check():
    books = load(HERE / "returns.json.gz")
    originals = {dose: load(HERE.parent / f"books{dose}.json.gz") for dose in (96, 192)}
    summary = Counter()
    shots_read = echoes = 0
    all_results = {}
    for width, data in books.items():
        results = {}
        for key, row in data["panels"].items():
            guide, occ, emitter = key.split("/")
            original = originals[192][width]
            rows = original["trials"][guide][occ]["trials"]
            (control,) = [
                v
                for k, v in rows.items()
                if k.endswith("/2") and int(k.split("/")[0]) % 10**6 == int(emitter)
            ]
            assert (
                row["flight"] == control["flight"]
                and row["landmarks"] == control["survey"]["members"]
            )
            _, p, y, f, o = row["landmarks"]
            assert row["landing"] == (f if (guide, occ) == ("ring", "1") else o)
            for i, arm in row["arms"].items():
                longer, readings = shots(row, arm, data["roster"])
                assert row["caught_bids"] == control["closing"]
                assert arm["opening_bids"] == row["caught_bids"]

                def operations(bids):
                    return [
                        {
                            home: [word % 8 for word in bytes.fromhex(raw)]
                            for home, raw in bid.items()
                        }
                        for bid in bids
                    ]

                for shot in arm["shots"].values():
                    before_b, before_c = arm["opening_bids"]
                    after_b, after_c = shot["closing_bids"]
                    assert before_c == after_c and operations(before_b) == operations(
                        after_b
                    )
                    assert (before_b != after_b) == (emitter == "15")
                shots_read += len(readings)
                echoes += sum(len(ids) for _, ids in readings.values())
                ratios = []
                for dose in (96, 192):
                    d = GEOM["survey"](
                        {"survey": arm["surveys"][str(dose)]}, dose, data["roster"]
                    )
                    assert all(F(1, 4) < d[y, j] < 1 for j in (f, o))
                    ratios.append(d[y, f] / d[y, o])
                if (emitter, guide, i) == ("788132", "bypass", "0"):
                    assert longer == "F" and readings["both"][1] == {
                        "F": (9, 14),
                        "O": (11, 13),
                    }
                    for dose, panel in originals.items():
                        src = panel[width]
                        ((_, before),) = [
                            (k, v)
                            for k, v in src["trials"][guide][occ]["trials"].items()
                            if k.endswith("/2")
                            and int(k.split("/")[0]) % 10**6 == int(emitter)
                        ]
                        d = GEOM["survey"](before, dose, src["roster"])
                        assert d[y, f] > d[y, o]
                    assert ratios == (
                        [F(191, 190), F(1)] if occ == "0" else [F(96, 95), F(382, 381)]
                    )
                results[key, i] = longer, tuple(ratios), readings
                summary[width, longer] += 1
        all_results[width] = results
    assert summary == Counter(
        {
            (w, n): v
            for w in ("14", "18")
            for n, v in (("F", 4), ("O", 8), ("undetermined", 12))
        }
    )
    for k, (longer, ratios, readings) in all_results["14"].items():
        other, _, held = all_results["18"][k]
        assert (longer, readings) == (other, held)
    assert (shots_read, echoes) == (240, 288)
    print(
        f"{shots_read} bilateral/control shots; Y records {echoes} direct echoes across both collars."
    )
    print(
        "Per collar and release time, strict containment: F longer in 4, O in 8, 12 unordered."
    )
    print(
        "Far bypass phase 0: Y dates F at entries 9→14 and O at 11→13. "
        "One pilot in each. At 192 grants, the armed vacant work lengths coincide."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
