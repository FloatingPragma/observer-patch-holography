"""Recover the incoming branch, the immediate return and the restored-work readings."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PI = HERE.parents[1]
OPT = PI / "energy/rest_pair/optical_x"
WORK = run_path(str(OPT / "read.py"))
ANALYSER = run_path(str(OPT / "two_analysers/read.py"))
SIGNED = run_path(str(OPT / "two_analysers/charge.py"))
PACKET = PI / "joint/exit_charge/return_clock/field_reversal/common_receiver/packet"
SOURCE = run_path(str(PACKET / "read.py"))
X = WORK["X"]
A, B = 33363969, 33360896


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def charged_branches(row, old, order, chart, gains, old_chart):
    def assay(bids, u):
        spent = 0
        paid = []
        for added, (src, dst, sent, receipt, _, _) in bids:
            assert src == u and chart[u][0][sent % 8] == dst
            assert receipt == 8 * (sent // 8) + 3 + chart[dst][1].index(u)
            spent += added
            paid.append((sent % 8, spent))
        hand, first_cost = paid[0]
        assert paid == [((hand + j) % 3, first_cost + j) for j in range(3)]
        return 2 - first_cost, hand

    def inventory(u, stock, hand):
        return stock * gains[u] + sum(gains[u] - gains[v] for v in chart[u][0][:hand])

    delta = 0
    for u in (A, B):
        values = []
        for step, key in ((1, "first"), (2, "second")):
            state = assay(row["branch"][str(step)][str(u)], u)
            assert state == SOURCE["assay"](old["prices"][key][str(u)], old_chart, u)
            values.append(inventory(u, *state))
        delta += values[1] - values[0]
    assert delta == Fraction(1 if order[-1] == "p" else -1, 3)
    return delta


def payments(row, route, ring, bits, order, chart):
    s, i, a, b, c, t = ring
    branches = {"p": [s, i, a], "n": [t, c, b, a]}
    bridge = [
        a,
        b,
        33360903,
        33360900,
        33363971,
        33363974,
        33363973,
        33358338,
        33358343,
        33358340,
        32670723,
        32670744,
        32670751,
        32670748,
        32670739,
        32676876,
        X,
    ]
    assert not set(bridge[:-1] + ring).intersection(route) and len(bridge) == 17
    expected = []
    for branch in order:
        for j, (u, v) in enumerate(zip(branches[branch], branches[branch][1:])):
            expected.append((int(j == 0), u, v))
    expected += [(1, b, c)] + [(0, u, v) for u, v in zip(bridge, bridge[1:])]
    entries = row["events"]
    assert len(expected) == len(entries)
    masks = dict.fromkeys(chart, 0)
    masks.update(dict(zip((a, i, c), bits, strict=True)))
    pages = {u: {} for u in chart}
    issued, credits = Counter(route[:-1]), Counter(route[1:])
    for j, ((n, u, v), (fund, ticket)) in enumerate(
        zip(expected, entries, strict=True)
    ):
        assert n == fund
        if j == 6:
            assert row["before"] == [[masks[k], pages[k]] for k in (a, b, X)]
        emit = chart[u][0].index(v)
        inc = 3 + chart[v][1].index(u)
        issued[u] += 1
        credits[v] += 1
        assert ticket == [
            u,
            v,
            emit + 8 * masks[u],
            inc + 8 * masks[u],
            issued[u],
            credits[v],
        ]
        new = masks[u] | masks[v]
        if new != masks[v] and new.bit_count() == 2:
            pages[v][str(new)] = [v, credits[v]]
        masks[v] = new
        for k, stamp in pages[u].items():
            pages[v].setdefault(k, stamp)
    assert row["target_original"] == [1, 0, 0, 1]
    assert row["vacant_ticket"] == entries[-1][1]
    assert row["sample"] == [masks[X], pages[X]]
    assert credits[X] == 2
    if bits[0]:
        idx = bits[0] | (bits[2] if order[-1] == "p" else bits[1])
        assert row["sample"] == [7, {str(idx): [a, 1]}]
    else:
        assert row["sample"] == [0, {}]
    j = bridge[-2]
    assert row["hit"] == [
        X,
        j,
        8 * masks[X],
        8 * masks[X] + 3 + chart[j][1].index(X),
        1,
        credits[j] + 1,
    ]
    assert row["returns"] == {
        "optical": None,
        "dark": None,
        "probe": None,
        "joint": row["hit"],
    }
    d = WORK["A"]
    assert chart[X][0][1] == d
    assert row["report"] == [
        [0, {}],
        [
            X,
            d,
            8 * masks[X] + 1,
            8 * masks[X] + 3 + chart[d][1].index(X),
            2,
            credits[d] + 1,
        ],
        row["sample"],
    ]
    return row["sample"]


def restored(row, optical):
    roster = {int(u): pair for u, pair in optical["roster"].items()}
    first = {int(u): tuple(v) for u, v in optical["first"].items()}

    def funds(a, x):
        return [
            [WORK["A"]] * a,
            [X] * x,
            [WORK["PROBES"][1]],
            [WORK["M"]],
            [WORK["K"]],
            [WORK["B"], WORK["M"]],
        ]

    target = WORK["trace"](
        roster, first, funds(1, 1), optical["rows"]["optical"]["1/1"], 1
    )
    assert SIGNED["check"](row["optical"]) == -3
    assert row["lane"] == 1
    spectra = []
    for key, trial in row["probes"].items():
        held = int(key)
        states = trial["states"]
        assert states[str(X)] == [held, 0]
        if held:
            assert SIGNED["check"](states) == -3
        baseline = optical["rows"]["optical" if held else "A"]
        assert set(trial["offers"]) == set(baseline)
        approved = []
        for label, bid in trial["offers"].items():
            a, x = map(int, label.split("/"))
            raw = bid["words"]
            for stage in raw:
                ANALYSER["scatter"](optical["roster"], stage)
            data = ANALYSER["projection"](raw)
            assert len(data) == 6 and data[: len(baseline[label])] == baseline[label]
            start = first | {X: (held, 0)}
            closure = WORK["trace"](roster, start, funds(a, x), data, row["lane"])
            assert closure[1] == bid["lane"]
            ok = WORK["score"](roster, data)
            assert ok == ((a, x) == (1, 2 - held)) == (closure == target)
            if ok:
                approved.append(sum(map(len, funds(a, x))))
        assert approved == [8 - held]
        spectra.append((held, approved[0]))
    return sorted(spectra)


def main():
    data, prior, optical = (
        load(HERE / "books.json.gz"),
        load(PACKET / "books.json.gz"),
        load(OPT / "books.json.gz"),
    )
    assert set(data) == {
        f"{s}/{bits}" for s in (-1, 1) for bits in ("124", "142", "000")
    }
    ring, rim = prior["ring"], prior["rim"]
    calibration = run_path(str(PI / "joint/exit_charge/read.py"))
    boundary = [Fraction(sum(tasks), 3) for tasks in calibration["TASKS"]]
    exits = load(calibration["CHARGE"] / "buried_target/books.json.gz")
    response = calibration["exit_calibration"](exits, boundary, ring + rim)
    gains = dict(zip(ring + rim, response + boundary, strict=True))
    for case, group in data.items():
        s, lab = case.split("/")
        flight = optical[f"{s}/flight"]
        assert group["launch"] == flight["ref"]
        route = ANALYSER["path_and_doors"](int(s))
        bits = tuple(map(int, lab))
        signs = []
        observed = []
        bills = []
        assert set(group["panels"]) == {"pn", "np"}
        for order in ("pn", "np"):
            row = group["panels"][order]
            assert row["order"] == order
            chart = {int(u): cols for u, cols in row["chart"].items()}
            for u, (doors, inlets) in chart.items():
                grid = ANALYSER["GRID"]
                assert doors == [
                    None if grid["G"]["drains"](202, v) else v for v in grid["peers"](u)
                ]
                assert [i for i in inlets if i is not None] == ANALYSER["GRID"][
                    "inbound"
                ](u)
            old = prior["cases"][f"124/off/{order}"]
            old_chart = {int(u): cols for u, cols in prior["roster"].items()}
            signs.append(charged_branches(row, old, order, chart, gains, old_chart))
            observed.append(payments(row, route, ring, bits, order, chart))
            bills.append(restored(row, flight))
        assert signs == [Fraction(-1, 3), Fraction(1, 3)]
        assert (observed[0] != observed[1]) == bool(bits[0])
        assert bills == [[(0, 8), (1, 7)]] * 2
        neg, pos = (group["panels"][k] for k in ("pn", "np"))
        assert neg["events"][6:] == pos["events"][6:]
        assert neg["probes"] == pos["probes"] and neg["returns"] == pos["returns"]
        assert neg["report"][:2] == pos["report"][:2]

        def contrast(panel):
            p = {k: int(v is not None) for k, v in panel["returns"].items()}
            return p["joint"] - p["probe"] - p["optical"] + p["dark"]

        assert (contrast(neg), contrast(pos)) == (1, 1)
        assert (contrast(pos) - contrast(neg)) / (signs[1] - signs[0]) == 0
        print(
            f"{case}: branch {-1}/3 and +1/3; both quoted −3 at X, and cost eight or seven grants."
        )
    print(
        "Joint optical and probe deposits give the same one immediate return for either branch. Each deposit alone gives zero."
    )


if __name__ == "__main__":
    assert __debug__
    main()
