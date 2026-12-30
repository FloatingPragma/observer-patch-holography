"""Read the interior and exterior books independently on two marked outlet clocks."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))
E = run_path(str(HERE.parent / "entropy.py"))
DRIVE = E["DRIVE"]
SITES, REC, R = F["SITES"], F["REC"], F["R"]
BASE = (1, 1, 1, 1)
CENTRE = (2, 1, 1, 1)
HELD = (1, 4, 1, 1)
GRID = tuple((i, j) for i in range(3) for j in range(3))


def active_plan():
    plan = F["forecast"]((1, 5, 2, 2))
    assert sha256(bytes(plan["payers"])).hexdigest() == (
        "3897a59a692af00782058edcd97a4b978666db9bde8678009858eac4dd2b2281"
    )
    return plan


def self_paid(word):
    return bool(word) and int(word[:2], 16) < 3


def marked_sources(outside, side, total=None, active_return=None):
    """Read the outside journals with a tagged return or a three-payer exit total."""
    marks = outside.total()
    u33 = Q(sum(n for (_, a, _), n in outside.items() if self_paid(a)), marks)
    u65 = Q(sum(n for (_, _, b), n in outside.items() if self_paid(b)), marks)
    if active_return is not None:
        assert side == 1 and total is None
        u0 = 9 * (active_return - 3 * u33 / 7)
    elif total is None:
        assert side == 0
        u0 = 9 * Q(sum(n for (_, a, _), n in outside.items() if a == "03020300"), marks)
    else:
        u0 = Q(9, 2) * (Q(1, 3) - 2 * u33 / 7 - Q(total, 54 * marks))
    u7 = 1 - u0 - u33 - u65
    return u0, u7, u33, u65


def inside_from_outside(source):
    u0, u7, u33, u65 = source
    a = 2 * u33 / 7
    b = (u0 + u65) / 3 + u7 + 5 * u33 / 21
    return E["decode"](a, b)


def capacities(records, tag):
    seen = defaultdict(set)
    for u, inner, outer in records:
        seen[inner].add((outer, u == 7) if tag else outer)
    return tuple(len(seen[i]) for i in GRID)


def capacity_law(support, probabilities):
    law = Counter()
    for capacity, p in zip(support, probabilities, strict=True):
        if capacity:
            law[capacity] += p
    return law


def frequency(events):
    return {k: Q(n, events.total()) for k, n in events.items()}


def read_census():
    archives = [
        R["load"](p)
        for p in (
            REC.parents[2] / "books.json.gz",
            REC / "books.json.gz",
            REC / "cycles.json.gz",
        )
    ]
    identical = None
    for key in sorted(archives[0]):
        _, states, sides = F["census"](*(x[key] for x in archives))
        samples, returns = Counter(), Counter()
        for setting in states:
            shots = archives[1][key]["".join(map(str, setting))]
            for u, step in zip(SITES, shots, strict=True):
                if step["payment"]["words"]["33"].endswith("01"):
                    probe = step["after"][2]
                    assert probe["payer"] == 33 and self_paid(probe["words"]["33"])
                    samples[u] += 1
                    returns[u] += probe["words"]["33"].endswith("00")
        assert [(returns[u], samples[u]) for u in SITES] == [
            (1, 9),
            (0, 3),
            (9, 21),
            (0, 3),
        ]
        for side, records in sides.items():
            assert len(set(records)) == len(records) == 36
            tagged = capacities(records, True)
            bare = capacities(records, False)
            assert tagged == (7, 7, 10, 3, 3, 0, 2, 2, 2)
            assert bare == (7, 7, 8 - side, 3, 3, 0, 2, 2, 2)
            inside_laws = []
            outer_laws = []
            for u in SITES:
                rows = [(i, o) for h, i, o in records if h == u]
                inside = Counter(i for i, _ in rows)
                outside = Counter(o for _, o in rows)
                true_source = tuple(Q(h == u) for h in SITES)
                assert marked_sources(outside, side, 54) == true_source
                if side == 0:
                    assert marked_sources(outside, side) == true_source
                assert inside_from_outside(true_source) == E["distribution"](inside)
                inside_laws.append(inside)
                outer_laws.append(frequency(outside))
            assert (outer_laws[0] == outer_laws[1]) == (side == 1)
            # Transfer funding probability from 65 to 7 at equal drive.
            # These donors have the same mark rate. dP is therefore the
            # difference of their inside counts divided by nine.
            slope = [Q(inside_laws[1][k] - inside_laws[3][k], 9) for k in GRID]
            assert slope == [Q(-1, 9), Q(-1, 9), Q(2, 9), 0, 0, 0, 0, 0, 0]
            if side == 1:
                for n in set(bare):
                    assert (
                        sum(z for z, k in zip(slope, bare, strict=True) if k == n) == 0
                    )
        projections = {s: Counter(rows) for s, rows in sides.items()}
        if identical is not None:
            assert identical == projections
        identical = projections
    return sides


def records(panel, archive):
    grants = DRIVE["read_grants"](panel, archive)
    tapes = [bytes.fromhex(t) for t in archive["books"]]
    start = [0] * 4
    for (_, u, end, history), stop in zip(grants, archive["cuts"], strict=True):
        ws = [t[a:b].hex() for t, a, b in zip(tapes, start, stop, strict=True)]
        # Count terminal issues in the three numbered payer journals.
        # The absorbing sink has no independent receipt book.
        exits = [
            (h, symbol)
            for h, word in zip(SITES, ws, strict=True)
            for symbol in bytes.fromhex(word)
            if symbol < 3 and panel["doors"][str(h)][symbol] == panel["sink"]
        ]
        assert exits == [end]
        assert self_paid(ws[1]) == (u == 7)
        outer = (history.get(65), ws[2], ws[3])
        yield end, u, (history.get(0), history.get(7)), outer
        start = stop


def check_calendar(entries, sides, weights, registration=None):
    exposures = entries[:-1]
    issue_count = Counter(end for end, _, _, _ in exposures)
    assert len(issue_count) == 6 and {h for h, _ in issue_count} == {7, 33, 65}
    if registration is not None:
        assert [row[1] for row in exposures] == registration["payers"][:-1]
    result = {}
    for side in (0, 1):
        hits = [(u, i, o) for end, u, i, o in exposures if end == (33, side)]
        inside = Counter(i for _, i, _ in hits)
        outside = Counter(o for _, _, o in hits)
        tagged, bare = capacities(hits, True), capacities(hits, False)
        assert (tagged, bare) == (
            capacities(sides[side], True),
            capacities(sides[side], False),
        )
        measured = tuple(Q(inside[k], len(hits)) for k in GRID)
        decoded = marked_sources(outside, side, issue_count.total())
        assert decoded == tuple(
            Q(sum(u == j for u, _, _ in hits), len(hits)) for j in SITES
        )
        assert inside_from_outside(decoded) == measured
        if side == 0:
            assert marked_sources(outside, side) == decoded
        else:
            # Only 33's signed entries on the two designated purchase cuts.
            probe = [
                following[3][1]
                for previous, following in zip(exposures, entries[1:], strict=True)
                if previous[3][1].endswith("01") and self_paid(following[3][1])
            ]
            returns = sum(word.endswith("00") for word in probe)
            assert (returns, len(probe)) == {
                BASE: (10, 36),
                CENTRE: (11, 45),
                HELD: (10, 45),
                (2, 3, 2, 1): (40, 144),
                (1, 5, 2, 2): (38, 144),
            }[weights]
            active = marked_sources(outside, side, active_return=Q(returns, len(probe)))
            assert active == decoded and inside_from_outside(active) == measured
            print("33 alone, designated active probe:", returns, "of", len(probe))
        forecast = F["tables"](sides[side], weights)
        if registration is not None:
            assert registration["marks"][str(side)] == forecast
        assert forecast == {
            "inside": F["histogram"](inside),
            "outside": F["histogram"](outside),
        }
        p0 = tuple(Q(n, 36) for n in tagged)
        entropy = E["entropy"](measured)
        capacity = sum(
            float(p) * log(n) for p, n in zip(measured, tagged, strict=True) if p
        )
        divergence = sum(
            float(p) * log(p / r) for p, r in zip(measured, p0, strict=True) if p
        )
        assert isclose(log(36) - entropy - capacity, divergence, abs_tol=1e-12)
        print(
            weights,
            "door",
            side,
            "marks",
            len(hits),
            "H",
            round(entropy, 9),
            "mean log capacity",
            round(capacity, 9),
            "relative entropy",
            round(divergence, 9),
        )
        result[side] = frequency(outside), measured
    return result


def main():
    sides = read_census()
    panel = R["load"](REC.parents[2] / "books.json.gz")["2026/1"]
    warm = len(F["LAB"]["WARM"])
    old = list(records(panel, R["load"](HERE.parent / "continuous/books.json.gz")))
    assert len(old) == 2227
    equal = check_calendar(old[warm : warm + 865], sides, BASE)
    centre = check_calendar(old[-1351:], sides, CENTRE)
    drives = []
    for prefix, weights in (
        ("", HELD),
        ("fixed-", (2, 3, 2, 1)),
        ("active-", (1, 5, 2, 2)),
    ):
        new = list(records(panel, R["load"](HERE / (prefix + "books.json.gz"))))
        registration = (
            active_plan()
            if prefix == "active-"
            else json.loads((HERE / (prefix + "forecast.json")).read_text())
        )
        assert [g[1] for g in new[:warm]] == list(F["LAB"]["WARM"])
        assert new[-1][1] == registration["payers"][-1]
        drives.append(check_calendar(new[warm:], sides, weights, registration))
    held, fixed, active = drives
    assert active[1][0] == equal[1][0] and active[0][0] != equal[0][0]
    assert active[1][1][2] == Q(260, 720)
    assert centre[1][0] == held[1][0] and centre[0][0] != held[0][0]
    assert centre[1][1][2] == Q(65, 225) and held[1][1][2] == Q(133, 315)
    for side in (0, 1):
        support = capacities(sides[side], False)
        reference = capacity_law(support, equal[side][1])
        altered = capacity_law(support, fixed[side][1])
        assert (reference == altered) == (side == 1)
        if side == 1:
            assert altered == {7: Q(2, 3), 3: Q(1, 6), 2: Q(1, 6)}
    assert fixed[1][1][2] == Q(11, 36)
    print(
        "Matched all exterior words at door 1. The active outside probe and three-payer exit total both predict the changed inner pair."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
