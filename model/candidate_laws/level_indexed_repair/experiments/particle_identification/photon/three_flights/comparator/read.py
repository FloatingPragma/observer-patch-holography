"""Decode only the close-delimited catcher books, then validate the routes and hidden settings."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
from itertools import combinations
from math import comb

HERE = Path(__file__).resolve().parent
setup = run_path(str(HERE / "geometry.py"))
peers = setup["peers"]
OLD = setup["prior"]["opt"]
SOURCE, CATCH = 1940, 160
LONG, OPTICAL, REF = 167, 417, 1601
LABEL = {OPTICAL: "O", REF: "R", LONG: "L"}


def words(u, raw, descending):
    doors = peers(u)
    payers = sorted(
        (v for v in doors if not OLD["GRID"]["drains"](202, v)), reverse=descending
    )
    return [
        ("out", doors[b]) if b < 3 else ("in", payers[b - 3])
        for b in bytes.fromhex(raw)
    ]


def receive(raw, down):
    entries = words(CATCH, raw, down)
    # Stop on the first real closing receipt. The same paying neighbour can
    # later appear through feedback from the catcher.
    close = entries.index(("in", LONG))
    return "".join(LABEL[v] for side, v in entries[:close] if side == "in")


def read_pair(first, second):
    if (first, second) == ("OR", "RO"):
        return 0
    if first == second == "OR":
        return -1
    if first == second == "RO":
        return 1
    assert first == second and first in ("O", "R", "")
    return None


def audit(pages, down, paths, block):
    logs = {
        int(k): words(int(k), raw, True if int(k) != CATCH else down)
        for k, raw in pages.items()
    }

    def count(outgoing):
        return Counter(
            (u, v) if outgoing else (v, u)
            for u, rows in logs.items()
            for side, v in rows
            if (side == "out") == outgoing
        )

    assert count(True) == count(False)
    assert logs[SOURCE] == [("out", p[1]) for p in paths]
    assert logs.get(1603, []) in ([], [("in", 1606)])
    interior = [set(path[1:-1]) for path in paths]
    assert not any(x & y for x, y in combinations(interior, 2))
    for i, path in enumerate(paths):
        missing = (i == 1 and block in ("no-science", "neither")) or (
            i == 2 and block in ("no-ref", "neither")
        )
        if missing:
            assert logs[path[1]] == [("in", SOURCE)]
            continue
        required = defaultdict(list)
        for a, b in zip(path, path[1:]):
            required[a].append(("out", b))
            required[b].append(("in", a))
        for u in set(path[1:-1]):
            assert logs[u][: len(required[u])] == required[u], (u, logs[u], required[u])
    if block == "no-ref":
        assert logs[REF][:2] == [("in", CATCH), ("out", CATCH)]
        end = logs[CATCH]
        assert (
            end.index(("in", LONG)) < end.index(("out", REF)) < end.index(("in", REF))
        )
    return logs[CATCH]


def measured_setting(pages, gates):
    # Five gate observers each report the destination of their first paid
    # issue, before any return from 160. No opening settings enter.
    def first(gate):
        return next(b for b in bytes.fromhex(pages[str(gate)]) if b < 3)

    return sum(peers(gate)[first(gate)] == side for gate, side in gates)


def coincidence_setting(comparisons):
    # Accept one crossing. Require that every physical arrangement with a
    # given measured number of side payments agrees, including wrong settings.
    resolved = {k: set(answers) for k, answers in comparisons.items()}
    assert set(resolved) == set(range(6)) and all(
        len(v) == 1 for v in resolved.values()
    )
    (middle,) = [k for k, v in resolved.items() if v == {0}]
    for k, v in resolved.items():
        assert v == {(middle > k) - (middle < k)}
    return middle


def main():
    archive = OLD["load"](HERE / "books.json.gz")
    reference, gates, closing = setup["find"]()
    assert len(reference) - 1 == 16 and len(gates) == 5 and len(closing) - 1 == 30
    keys = set()
    held = calibration = 0
    for target, base, turns, mask in setup["experiments"]():
        path = setup["expand"](base, turns, mask)
        histogram = Counter()
        comparisons = defaultdict(list)
        for setting in range(32):
            other = setup["expand"](reference, gates, setting)
            for block in (
                ["open", "no-science", "no-ref", "neither"]
                if target == "s2.1"
                else ["open"]
            ):
                seen = []
                for descending in (False, True):
                    k = setup["key"](target, setting, block, descending)
                    keys.add(k)
                    pages = archive[k]
                    seen.append(receive(pages[str(CATCH)], descending))
                    audit(pages, descending, [closing, path, other], block)
                    if block == "open":
                        measured = measured_setting(pages, gates)
                        assert measured == setting.bit_count()
                value = read_pair(*seen)
                if block == "open":
                    comparisons[measured].append(value)
                    truth = (len(path) > len(other)) - (len(path) < len(other))
                    assert value == truth
                    if value == 0:
                        histogram[setting.bit_count()] += 1
                else:
                    assert value is None
                    assert (
                        seen[0]
                        == {"no-science": "R", "no-ref": "O", "neither": ""}[block]
                    )
        units = (len(path) - len(reference)) // 2
        assert coincidence_setting(comparisons) == units
        assert len(path) == len(reference) + 2 * units
        assert histogram == {units: comb(5, units)}
        if target.startswith("s"):
            held += 1
        else:
            calibration += 1
    # The closing route and the optical route stay fixed on each row.
    for target, expected in (("s2.-1", [1, 2]), ("s4.1", [1, 1])):
        for reverse in (False, True):
            intervals = []
            for setting in (0, 3):
                words160 = archive[setup["key"](target, setting, "open", reverse)][
                    str(CATCH)
                ]
                receipts = [
                    u for side, u in words(CATCH, words160, reverse) if side == "in"
                ]
                intervals.append(receipts.index(LONG) - receipts.index(OPTICAL))
            assert intervals == expected
    assert held == 4 and calibration == 16
    assert keys == archive.keys() and len(keys) == 1472
    print(
        "Four optical settings and",
        calibration,
        "fixed-source controls agree at every reference placement. 1,472 fully paired trials; six settings, five observed coincidences.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
