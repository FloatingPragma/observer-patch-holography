"""Acquire or read the held width-56 comparison of work bills and crest ordinals."""

from bisect import bisect_right
from dataclasses import replace
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
BUYERS = READ["BUYERS"]


def acquire():
    rig = run_path(str(HERE / "acquire.py"))
    from continuation import advance_reserved, reserve

    science = rig["expose"](56)
    lab, named = rig["LAB"], rig["name"]
    mesh, ix, _, _, rim, _ = lab["setup"](220)
    striped, locations = lab["WIDE"]["opening"](56, False)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for i in range(striped.sink):
        j = ix(named(striped, i))
        assert mesh.active[j] == striped.active[i]
        stock[j], hand[j] = striped.stock[i], striped.hand[i]
    mesh = replace(mesh, stock=stock, hand=hand)
    coord = {p: ix(named(striped, i)) for p, i in locations.items()}
    buyers, doors, watch = rig["geometry"](mesh, coord)
    bank = rig["Settlement"](mesh)
    paid = rig["arm"](bank, coord, "both")
    assert bank.settled and bank.sent[rim].sum() == 0
    before = rig["words"](bank, watch)
    sales = {}
    for buyer in buyers:
        grant = {watch[buyer]: 192}
        fork = reserve(bank, grant)
        advance_reserved(fork, grant)
        assert fork.settled and not fork.remaining and fork.sent[rim].sum() == 0
        assert fork.funding_log == {(watch[buyer], len(before[buyer]) // 2): (192,)}
        after = rig["words"](fork, watch)
        assert all(after[u].startswith(prefix) for u, prefix in before.items())
        sales[f"{buyer}/192"] = {u: word[len(before[u]) :] for u, word in after.items()}
    return {
        "science": science,
        "survey": {
            "doors": doors,
            "buyers": buyers,
            "paid": paid,
            "before": before,
            "sales": sales,
        },
    }


def price_numerators(survey, buyers, dose):
    counts = {}
    for payer in buyers:
        tails = survey["sales"][f"{payer}/{dose}"]
        READ["check_pairs"](survey["doors"], tails)
        for buyer in buyers:
            word = bytes.fromhex(tails[str(buyer)])
            counts[buyer, payer] = sum(w % 8 < 3 for w in word)
    return {
        (u, v): counts[u, u] + counts[v, v] - counts[u, v] - counts[v, u]
        for u, v in combinations(buyers, 2)
    }


def calibration():
    four = BUYERS[:4]
    source = READ["load"](HERE / "science.json.gz")
    costs = price_numerators(READ["load"](HERE / "work.json.gz"), four, 96)
    groups = {1: [], 2: [], 3: []}
    marks = {}
    for u in four:
        word = READ["decode"](source["science"]["both"]["books"], u)
        marks[u] = READ["PULSE"]["readings"](word).index(1) + 1
    for (u, v), bill in costs.items():
        delta = marks[v] - marks[u]
        assert delta % 2 == 0
        groups[delta // 2].append(Fraction(bill, 288))
    cuts = [(max(groups[k]) + min(groups[k + 1])) / 2 for k in (1, 2)]
    top = min(groups[3])
    cuts.append(top + (top - max(groups[2])) / 2)
    assert cuts == [Fraction(k, 576) for k in (857, 1025, 1147)]
    return cuts


def audit():
    raw = READ["load"](HERE / "marks.json.gz")
    science, survey = raw["science"], raw["survey"]
    ref = READ["load"](HERE / "science.json.gz")
    assert science["buyers"] == survey["buyers"] == list(BUYERS)
    assert science["doors"] == survey["doors"] == ref["doors"]
    assert science["points"] == ref["points"]
    assert set(science["science"]) == READ["ARMS"]
    marks = {}
    for arm, trial in science["science"].items():
        assert trial["paid"] == ref["science"][arm]["paid"]
        READ["check_pairs"](science["doors"], trial["books"])
        marks[arm] = []
        for i, u in enumerate(BUYERS):
            n = 2 * i + 3
            word = READ["decode"](trial["books"], u)
            groups = [g for g in READ["PULSE"]["READ"]["groups"](word) if "2" in g][:n]
            assert all(g.count("2") == 1 for g in groups)
            marks[arm].append(READ["PULSE"]["readings"](word)[:n])
    assert science["science"]["both"]["books"] == science["science"]["swapped"]["books"]
    assert survey["paid"] == science["science"]["both"]["paid"]
    READ["check_pairs"](survey["doors"], survey["before"])
    for i, u in enumerate(BUYERS):
        old = READ["decode"](science["science"]["both"]["books"], u)
        new = READ["decode"](survey["before"], u)
        n = len(marks["both"][i])
        stop = READ["PULSE"]["closed_prefix"](old, n) if n else 0
        assert old[:stop] == new[:stop]
    assert set(survey["sales"]) == {f"{u}/192" for u in BUYERS}
    cuts = calibration()
    paid = price_numerators(survey, BUYERS, 192)
    crests = {}
    for i, u in enumerate(BUYERS):
        n = 2 * i + 3
        readings = marks["both"][i]
        for arm in ("blank", "left", "right"):
            assert marks[arm][i] == [0] * n
        if len(readings) < n:
            crests[u] = "unclosed"
        elif readings == [0] * (n - 2) + [1, -1]:
            crests[u] = n - 1
        else:
            crests[u] = "quiet" if all(x == 0 for x in readings) else "wrong"
    rows = []
    for (u, v), bill in paid.items():
        index = 1 + bisect_right(cuts, Fraction(bill, 576))
        observed = (
            crests[v] - crests[u]
            if isinstance(crests[v], int) and isinstance(crests[u], int)
            else None
        )
        rows.append((u, v, bill, index, observed))
    return crests, rows


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--native"], ["--record"])
    if sys.argv[1:]:
        writer = run_path(str(HERE / "acquire.py"))["record"]
        writer(HERE / "marks.json.gz", acquire(), sys.argv[1] == "--record")
    crests, rows = audit()
    assert list(crests.values()) == [2, 4, 6, 8, 10]
    bins = [[bill for _, _, bill, value, _ in rows if value == k] for k in range(1, 5)]
    assert list(map(sorted, bins)) == [
        [749, 750, 752, 756],
        [963, 967, 970],
        [1085, 1093],
        [1175],
    ]
    assert all(2 * k == observed for _, _, _, k, observed in rows)
    assert (
        min(abs(bill - cut) for _, _, bill, _, _ in rows for cut in (857, 1025, 1147))
        == 28
    )
    print("Registered crests by receiver", crests)
    for row in rows:
        print(*row)
    print(
        "Joint predictions passing out of ten",
        sum(2 * b == o for _, _, _, b, o in rows),
    )
