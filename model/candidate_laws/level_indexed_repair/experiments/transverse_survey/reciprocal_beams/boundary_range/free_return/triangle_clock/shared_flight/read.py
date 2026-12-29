"""Pair one unsteered grant's geometric window and the source reading on its actual path."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE.parent / "read_triangle.py"))
FREE, TRIANGLE = lab["FREE"], lab["TRIANGLE"]
GRANT = 43


def measurements(seed, m, arm):
    sites = lab["site_books"](seed, m)
    donors = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in (0, 2, 4, 6)]
    assert donors == [1 - ((m >> j) & 1) for j in range(4)]
    obs = lab["Reader"](sites)
    early = {}
    for n, raw in enumerate(arm["flights"][:GRANT], 1):
        before = tuple(
            (
                h,
                obs.sites[h]["credit"],
                obs.sites[h]["debit"],
                obs.sites[h]["hand"],
                tuple(obs.sites[h]["sent"]),
            )
            for h in sorted(TRIANGLE)
        )
        path, legs = obs.read(raw, 47)
        assert path[-1] not in sites
        if n in (7, 14, 43):
            early[n] = sum(v == 47 for v in path[1:])
    # Give the composite reader the full local tapes and even the comparable
    # ordering of their events on the paid chain. Include bilateral identities,
    # each vertex's own issue/receipt dates and the payload in its local words.
    local = tuple((h, raw.get(str(h), "")) for h in sorted(TRIANGLE))
    appearances = []
    for ticket, sent, got in legs:
        at_s = sent if sent[0] in TRIANGLE else None
        at_r = got if got and got[0] in TRIANGLE else None
        if at_s or at_r:
            appearances.append((ticket, at_s, at_r))
    vertex_view = (before, local, tuple(appearances))
    trips = lab["triangular_counts"](path, legs)
    assert early[GRANT] == len(trips)
    witnesses = []
    for j in range(len(trips) - 1):
        if trips[j][0] != (1, 1, 1) or trips[j + 1][0] != (1, 1, 1):
            continue
        _, s, _ = trips[j]
        _, _, e = trips[j + 1]
        assert legs[s][1][0] == legs[e - 1][2][0] == 47
        assert legs[e - 1][2][2] - legs[s][1][2] + 1 == 3
        first9 = next((i for i in range(s + 1, e) if path[i] == 9), None)
        witness = dict(
            start=legs[s],
            finish=legs[e - 1],
            traversals=[2, 2, 2],
            spent=e - s,
            creditBins=3,
            contact=None,
        )
        if first9 is not None:
            i = first9
            enter, leave = legs[i - 1], legs[i]
            assert (
                enter[2][0] == leave[1][0] == 9
                and enter[2][1] + 1 == leave[1][1]
                and enter[2][2] == leave[1][2]
            )
            witness["contact"] = dict(
                previous=path[i - 1], next=path[i + 1], incoming=enter, outgoing=leave
            )
        witnesses.append(witness)
    return vertex_view, dict(
        source=donors, parity=sum(donors) % 2, credits=early, doubleWindow=witnesses
    )


def classes(readings):
    grouped = defaultdict(list)
    for m, (signature, _) in readings.items():
        grouped[signature].append(m)
    return sorted(grouped.values())


def check():
    data = lab["load"](FREE / "held-books.json.gz")
    readings = {m: measurements(1503, m, data[f"1503/{m}"]) for m in range(16)}
    cells = classes(readings)
    pairs = []
    selected = []
    for m in range(16):
        view, row = readings[m]
        a, b, c = (row["credits"][i] for i in (7, 14, 43))
        observed = [2 - a // 3 - int(c % 3 == 0), 2 - int(b == 0) - int(c >= 3)]
        assert observed == [sum(row["source"][2:]), sum(row["source"][:2])]
        assert int(c >= 3) == 1 - row["source"][0]
        if m & 2 == 0:
            assert view == readings[m + 2][0]
            even, odd = sorted((m, m + 2), key=lambda i: readings[i][1]["parity"])
            pairs.append([even, odd])
        wins = row["doubleWindow"]
        if wins:
            assert len(wins) == 1
            rec = wins[0]
            turn = rec["contact"]
            assert turn and turn["previous"] == 2 and turn["next"] in (2, 18)
            assert turn["incoming"][0] == (2, 0, 661)
            assert turn["incoming"][2][2] == turn["outgoing"][1][2] == 1966
            assert (rec["start"][1][2], rec["finish"][2][2]) == (1921, 1923)
            assert int(turn["next"] == 18) == row["parity"]
            assert rec["spent"] == 254
            selected.append(m)
    assert selected == [5, 7, 9, 11]
    assert all(
        sum(readings[m][1]["parity"] for m in group) * 2 == len(group)
        for group in cells
    )
    assert all((e in selected) == (o in selected) for e, o in pairs)
    assert [p for p in pairs if p[0] in selected] == [[5, 7], [9, 11]]
    # For the two contributing pairs each odd maximum ≤ sqrt(3)/16, in (cT)^2.
    cap = Q(1, 16)
    necessary = Q(4) / (2 * cap)
    remaining = (4 - 2 * cap * 8 * 3) / 6
    return dict(
        opening=1503,
        grant=GRANT,
        vertexClasses=cells,
        evenOddPairs=pairs,
        certifiedTurns=selected,
        oddAreaCapInSqrtThree=str(cap),
        commonGainFloorInLogThreeOverSqrtThree=str(necessary),
        illustrativeRemainingInLogThree=str(remaining),
        placements={m: row for m, (_, row) in readings.items()},
    )


def controls():
    # The path selector and the conditional readout are frozen from 1503.
    # Test coverage as well as successes on the four other complete finite archives.
    data = lab["load"](FREE / "books.json.gz")
    out = {}
    for s in range(1499, 1503):
        outcomes = Counter()
        exposed = []
        augmented = {}
        for m in range(16):
            view, row = measurements(s, m, data[f"{s}/{m}"])
            candidates = row["doubleWindow"]
            if not candidates:
                outcomes["no double circuit"] += 1
                continue
            d = candidates[0]["contact"]
            if not d or d["previous"] != 2 or d["next"] not in (2, 18):
                outcomes["other contact"] += 1
                continue
            ans = int(d["next"] == 18)
            augmented[m] = (view, d)
            outcomes["correct" if ans == row["parity"] else "wrong"] += 1
            exposed.append(
                dict(
                    placement=m,
                    firstWindow=candidates[0],
                    actual=row["parity"],
                    prediction=ans,
                )
            )
        collision = []
        if s == 1502:
            assert augmented.keys() == {8, 9} and augmented[8] == augmented[9]
            assert set(rec["actual"] for rec in exposed) == {0, 1}
            collision = [8, 9]
        out[str(s)] = dict(
            outcomes=dict(outcomes),
            readable=exposed,
            identicalVertexAndRelayRecords=collision,
        )
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--controls", action="store_true")
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = controls() if opts.controls else check()
    path = HERE / ("controls.json" if opts.controls else "readings.json")
    raw = json.dumps(result, indent=2) + "\n"
    if opts.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Verified the named grant, controls and matched journals.", result.keys())
