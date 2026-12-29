"""Which readings determine a positive variance when the source exposure is unknown?"""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cases import cases, reader, lab  # noqa: E402


def records():
    marks = reader["load"](HERE / "marks.json.gz")
    result = {}
    for key, cold, cuts, gates, _, start, raw in cases():
        early = reader["book"](raw["early"])
        _, _, _, source, probes = lab["measure"](start, early, raw, cuts, set(gates))
        middle = reader["after_source"](start, early)
        rows, _, _, issued, received, _, _ = reader["incidence"](
            middle, reader["book"](raw["probes"])
        )
        tickets = []
        for ticket, src, dst in probes:
            a, b = rows[issued[tuple(ticket)]], rows[received[tuple(ticket)]]
            assert tuple(src) == a[:3] and tuple(dst) == b[:3] and a[4:] == b[4:]
            tickets.append((tuple(ticket), tuple(src), tuple(dst), a[5]))
        port, land = next((k[1], dst[0]) for k, src, dst in probes if k[0] == 43)
        assert land == cold[43]["near"][port]
        count = []
        for h, (first, second) in zip(gates, marks["marks"][key], strict=True):
            word = early.get(h, b"")
            assert first == start[h]["credit"] + start[h]["debit"]
            assert all((w & 7) >= 3 for w in word)
            # Every enrolled event between these two marked versions is a
            # receipt, so its span equals the advance of this catcher's clock.
            assert (
                second - first == len(word) == middle[h]["credit"] - start[h]["credit"]
            )
            count.append(len(word))
        assert sum(count) - 6 == source
        result[key] = dict(
            count=tuple(count),
            tickets=tuple(sorted(tickets)),
            z=int(source),
            inward=land in cuts[6][0],
            land=land,
        )
    assert len(result) == 224 and len(marks["sameEndpointHistories"]) == 8
    return gates, result


def lookup(table, keys, reading, target):
    groups = defaultdict(set)
    for k in keys:
        groups[reading(table[k])].add(table[k][target])
    return groups


def score(table, keys, groups, reading, target):
    scores = dict(correct=0, wrong=0, ambiguous=0, unseen=0)
    for k in keys:
        alternatives = groups.get(reading(table[k]), set())
        if len(alternatives) == 1:
            scores["correct" if table[k][target] in alternatives else "wrong"] += 1
        else:
            scores["ambiguous" if alternatives else "unseen"] += 1
    return scores


def run():
    gates, table = records()
    design = [k for k in table if not k.startswith("1505/")]
    held = [k for k in table if k.startswith("1505/")]
    assert (len(design), len(held)) == (192, 32)

    def key_counts(pair, indices):
        return tuple(pair["count"][i] for i in indices)

    needed = {}
    for k, other in combinations(design, 2):
        a, b = table[k], table[other]
        if a["z"] != b["z"]:
            diff = [
                i
                for i, (x, y) in enumerate(zip(a["count"], b["count"], strict=True))
                if x != y
            ]
            if len(diff) == 1:
                needed.setdefault(diff[0], [k, other])
    minimal = sorted(needed)
    active = [i for i in range(len(gates)) if any(table[k]["count"][i] for k in design)]

    def projected(row):
        return key_counts(row, minimal)

    groups = lookup(table, design, projected, "z")
    assert all(len(t) == 1 for t in groups.values())

    def full(row):
        return row["count"]

    angular = lookup(table, design, full, "inward")
    scalar = lookup(table, design, lambda row: row["z"], "inward")

    witness = [table["1504/4/" + arm] for arm in ("baseline", "coreReversed")]
    assert witness[0]["tickets"] == witness[1]["tickets"] and [
        r["z"] for r in witness
    ] == [0, 2]
    ties = lookup(table, design, lambda v: v["tickets"], "z")
    spread = max(max(v) - min(v) for v in ties.values())
    biggest = next(g for g in ties if max(ties[g]) - min(ties[g]) == spread)
    extreme = [
        next(k for k in design if table[k]["tickets"] == biggest and table[k]["z"] == z)
        for z in (min(ties[biggest]), max(ties[biggest]))
    ]
    # Weighted design sources may have different means. A population consisting
    # entirely of either extreme has variance zero. A 50/50 mixture of the two
    # has the same detector word every time and variance spread^2 / 4.
    late = {}
    for k in held:
        omitted = {
            str(gates[i]): v
            for i, v in enumerate(table[k]["count"])
            if i not in active and v
        }
        late[k] = sum(omitted.values())
    branch = [table["1504/2/" + arm] for arm in ("baseline", "both")]
    assert (
        branch[0]["z"] == branch[1]["z"] and branch[0]["inward"] != branch[1]["inward"]
    )
    # The count on the full exterior boundary has both targets as distinct
    # readouts: forecast the held direction only on unambiguous training words.
    first, new = "1500/11/bothReversed", "1505/7/balanced"
    assert table[first]["count"] == table[new]["count"]
    assert angular[table[new]["count"]] == {True} and not table[new]["inward"]
    matched = dict(
        trials=[first, new],
        earlyReceipts={
            h: n for h, n in zip(gates, table[new]["count"], strict=True) if n
        },
        landings=[table[k]["land"] for k in (first, new)],
    )
    return dict(
        designTrials=len(design),
        heldTrials=len(held),
        outsideCatchers=gates,
        necessaryCatchers={gates[i]: needed[i] for i in minimal},
        minimumNumberForArbitraryDesignExposure=len(minimal),
        countWordsInMinimumDesignTable=len(groups),
        activeDesignCatchers=[gates[i] for i in active],
        frozenMinimumTableOn1505=score(table, held, groups, projected, "z"),
        frozenActiveSumOn1505=dict(
            correct=sum(n == 0 for n in late.values()), missedBy=late
        ),
        heldFullBoundaryCorrect=len(held),
        fourProbeTicketWords=len(ties),
        fixedPlacementAmbiguity=dict(
            opening=1504,
            mask=4,
            arms=["baseline", "coreReversed"],
            currents=[0, 2],
            mixtureVariance=1,
            tickets=witness[0]["tickets"],
        ),
        maximumTicketOnlyAmbiguity=dict(
            trials=extreme,
            currents=[table[k]["z"] for k in extreme],
            mixtureVariance=str(Fraction(spread**2, 4)),
        ),
        probeAt43=dict(
            heldContradiction=matched,
            sameAmountSamePlacement=dict(
                arms=["1504/2/baseline", "1504/2/both"],
                landings=[r["land"] for r in branch],
                z=branch[0]["z"],
            ),
            designUsingTotal=score(table, design, scalar, lambda r: r["z"], "inward"),
            designUsingAllCounts=score(table, design, angular, full, "inward"),
            heldUsingAllCounts=score(table, held, angular, full, "inward"),
        ),
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    res = run()
    data = json.dumps(res, indent=2) + "\n"
    file = HERE / "readings.json"
    if args.record:
        file.write_text(data)
    assert file.read_text() == data
    print(
        "Measured source, indistinguishable probe histories, detector minima and held forecasts verified."
    )
