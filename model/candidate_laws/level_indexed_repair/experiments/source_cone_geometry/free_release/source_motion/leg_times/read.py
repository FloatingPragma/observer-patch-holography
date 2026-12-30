"""Read three satellite clocks and place the original release between their motor receipts."""

from fractions import Fraction as F
from pathlib import Path
from math import isqrt
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "read.py"))
PULSE = run_path(str(HERE.parents[1] / "clock_ruler/reciprocal.py"))
PREFIX = PULSE["PREFIX"]
LABELS = ("XY", "YX", "YZ", "ZY")
# constant, Y/Z clock origins, reciprocal leg 1/2 radar times, three actual
# flight events, and outward/return arrivals for each of the four probes.
DIM = 16


def form(**values):
    row = [0] * DIM
    for i, v in values.items():
        row[int(i[1:])] = v
    return tuple(row)


def cut_book(shot, sources, panel):
    return [s for s in sources if shot["words"].get(str(s))], shot["bids"] == panel[
        "opening_bids"
    ]


def graph(shot, roster, stations, motors, label):
    rows = [{"words": shot["words"]}]
    edge = tuple(stations[:2])
    _, _, order, parents, _ = PREFIX["R"]["clock_order"](rows, roster, edge)
    site, pairs, _ = PREFIX["streams"](rows, roster, edge)
    anchors = {}
    ranges = {}
    periods = [0, 0, 0]
    counts = {m: 0 for m in motors}
    for i, (m, v, _, _) in enumerate(shot["ledger"]):
        assert m in motors and v in roster[str(m)]["doors"]
        counts[m] += 1
        assert counts[m] <= 3 * shot["turns"][motors.index(m)]
        if i % 3 == 2:
            group = shot["ledger"][i - 2 : i + 1]
            assert all(item[0] == m for item in group)
            assert [item[1] for item in group] == roster[str(m)]["doors"]
    assert [counts[m] for m in motors] == [3 * n for n in shot["turns"]]
    # A complete funded turn actually issues one payment on each door. Identify
    # deposits by payer, door, occurrence and sender/receiver payload and by
    # the position in the ordered turn ledger.
    for i, (m, v, credit, debit) in enumerate(shot["ledger"]):
        n = 1 + sum(line[0] == m and line[1] == v for line in shot["ledger"][:i])
        assert (0, m, v, n) in pairs and pairs[0, m, v, n]["receive"][1] == pairs[
            0, m, v, n
        ]["send"][1]
    for node, (u, tk, inc, _) in site.items():
        if inc and u in stations:
            j = stations.index(u)
            m = motors[j]
            if tk[1] == m and tk[3] <= shot["turns"][j]:
                periods[j] += 1
                f = list(form(v0=periods[j]))
                if j:
                    f[j] = 1
                anchors[node] = tuple(f)
    assert periods == shot["turns"]
    if label == "flight":
        tk1 = (0, *stations[:2], 1)
        tk2 = (0, *stations[1:], 1)
        chosen = [
            pairs[tk1]["send"][0],
            pairs[tk1]["receive"][0],
            pairs[tk2]["receive"][0],
        ]
        binds = []
        for j, n in enumerate(chosen):
            anchors[n] = form(**{f"v{5 + j}": 1})
            here = [
                (node, rr)
                for node, rr in anchors.items()
                if site[node][0] == stations[j]
                and site[node][2]
                and site[node][1][1] == motors[j]
            ]
            prior = [rr[0] for node, rr in here if node < n]
            after = [rr[0] for node, rr in here if node > n]
            assert after and prior
            binds.append(max(prior))
        ranges["flight"] = binds
    elif label in LABELS:
        i, j = ("XYZ".index(c) for c in label)
        k = LABELS.index(label)
        leg = (stations[i], stations[j])
        tickets = PULSE["echo_tickets"](rows, roster, leg)
        assert len(tickets) == 2
        for tk in tickets:
            n = 8 + 2 * k + int(tk[1:3] != leg)
            for which, lag in (("receive", 0), ("send", -1)):
                anchors[pairs[tk][which][0]] = form(
                    **{f"v{n}": 1, f"v{3 + min(i, j)}": lag}
                )
    known = {}
    inequalities = set()
    for n in order:
        before = set()
        for prev in parents[n]:
            before.update(known[prev])
            if prev in anchors:
                before.add(prev)
        known[n] = before
        if n in anchors:
            for prev in before:
                inequalities.add(
                    tuple(a - b for a, b in zip(anchors[n], anchors[prev], strict=True))
                )
    return inequalities, (order, parents, anchors), ranges


def measured(panel, cuts, reference, arm, h):
    run = panel["trials"][arm]
    trial = run["continuation"][h]
    chart = panel["roster"]
    stations = trial["stations"]
    motors = trial["motors"]
    snapshots = cuts[arm][h]
    assert (
        run["formation"] == reference["arms"][arm]["formation"]
        and run["opening_bids"] == reference["arms"][arm]["bids"]
    )
    raw = reference["arms"][arm]["shots"][h]["words"]
    prior = PREFIX["streams"](
        [{"words": raw}], reference["roster"], tuple(stations[:2])
    )[1]
    actual = PREFIX["streams"](
        [{"words": snapshots["flight"]["words"]}], chart, tuple(stations[:2])
    )[1]
    for u, v in zip(stations, stations[1:]):
        k = (0, u, v, 1)
        assert [actual[k][s][1] for s in ("send", "receive")] == [
            prior[k][s][1] for s in ("send", "receive")
        ]
        assert chart[str(u)]["doors"].index(v) == reference["roster"][str(u)][
            "doors"
        ].index(v)
        assert chart[str(v)]["incoming"].index(u) == reference["roster"][str(v)][
            "incoming"
        ].index(u)
    eq = {form(v3=1), form(v4=1)}
    dags = []
    statuses = {}
    for label, shot in trial["shots"].items():
        if label == "idle":
            assert not shot["done"]
            for u, page in shot["words"].items():
                for word in bytes.fromhex(page):
                    op = word % 8
                    assert (
                        int(u) if op < 3 else chart[u]["incoming"][op - 3]
                    ) in motors
        else:
            assert shot["done"]
            c = snapshots[label]
            assert all(shot["words"][s].startswith(t) for s, t in c["words"].items())
            touched, bid = cut_book(c, panel["sources"], run)
            statuses[label] = (bool(touched), bid)
            if label != "flight" and (touched or not bid):
                continue
        forms, g, bins = graph(shot, chart, stations, motors, label)
        eq.update(forms)
        dags.append(g)
        if label == "flight":
            marks = bins["flight"]
    return eq, dags, marks, statuses


def science(shot, roster, motors):
    result = {}
    for site, tape in shot["words"].items():
        counts = {}
        kept = []
        for raw in bytes.fromhex(tape):
            op = raw % 8
            sender = int(site) if op < 3 else roster[site]["incoming"][op - 3]
            counts[op] = counts.get(op, 0) + 1
            if sender not in motors or counts[op] > shot["turns"][motors.index(sender)]:
                kept.append(raw)
        if kept:
            result[site] = bytes(kept).hex()
    return result


def work_sign(trial, spans):
    """Gap between mean radial velocities, bounded by exact rational square-root brackets."""
    scale = 10**8
    intervals = []
    for squared in trial:
        floor = isqrt(squared.numerator * scale**2 // squared.denominator)
        intervals.append((F(floor, scale), F(floor + 1, scale)))
    a, b = spans

    def bound(low):
        return (
            intervals[2][not low] / b
            + intervals[0][not low] / a
            - intervals[1][low] * (1 / a + 1 / b)
        )

    lower, upper = bound(True), bound(False)
    if lower > 0:
        return 1
    if upper < 0:
        return -1
    raise AssertionError("Velocity change not resolved by square-root brackets")


def witness(home, arm, variant):
    # The same clock and radar constants, and exactly the same calibration
    # echo dates, are used for both competing assignments of the release.
    if home == 12:
        common = "3/4 5/4 1/4 1/4"
        times = (
            "13/4 35/8 11/2"
            if arm == "C3"
            else ("11/3 4 5" if variant == 0 else "15/4 4 5")
        )
        unused = "0 0 0 0 0 0 0 0"
        return tuple(map(F, ("1 " + common + " " + times + " " + unused).split()))
    common = "5/8 -1/4 1/8 1/8"
    times = "53/16 7/2 31/8" if variant else "25/8 7/2 31/8"
    echo = (
        "13/4 39/8 31/8 17/4 31/8 23/4 15/4 4"
        if arm == "C3"
        else "13/4 49/8 33/8 35/8 31/8 13/2 3 31/8"
    )
    return tuple(map(F, ("1 " + common + " " + times + " " + echo).split()))


def verify(panel, cuts, orig, arm, h):
    home = int(h)
    trial = panel["trials"][arm]["continuation"][h]
    source = panel["sources"]
    forms, dags, marks, checks = measured(panel, cuts, orig, arm, h)
    endpoints = cuts[arm][h]["flight"]
    clean = science(endpoints, panel["roster"], trial["motors"])
    assert M["flight"](home, clean, panel["roster"]) == trial["stations"]
    original = orig["arms"][arm]["shots"][h]["words"]
    assert all(original.get(site, "").startswith(tape) for site, tape in clean.items())
    closed = science(trial["shots"]["flight"], panel["roster"], trial["motors"])
    assert all(
        original.get(site, "").startswith(tape) for site, tape in closed.items()
    ) == (home == 12 or arm != "C3")
    assert checks["flight"] == (home == 12 and arm == "C3", True)
    if home == 12 and arm == "C3":
        c = source[1]
        assert set(endpoints["words"]) & {str(x) for x in source} == {str(c)}
        assert all(w % 8 >= 3 for w in bytes.fromhex(endpoints["words"][str(c)]))
        assert str(c) not in clean
    accepted = [name for name in LABELS if checks[name] == (False, True)]
    assert accepted == ([] if home == 12 else list(LABELS))
    assert marks == ([3, 3, 4 if arm == "C3" else 3] if home == 12 else [3, 2, 4])
    _, buyers = M["compare"](orig)
    ruler = run_path(str(M["SOURCE"].parents[1] / "read.py"))["calibration"](
        orig["survey"], buyers, orig["roster"]
    )[96]
    squares = [ruler[v, source[1]] for v in trial["stations"]]
    two = (home != 12 and arm == "C3") or (home == 12 and arm != "C3")
    signs = []
    for variant in range(1 + two):
        fit = witness(home, arm, variant)

        def dot(row):
            return sum(c * v for c, v in zip(row, fit, strict=True))

        assert all(dot(f) > 0 for f in forms)
        for order, parents, anchored in dags:
            PREFIX["R"]["extend_dates"](
                order, parents, {i: dot(row) for i, row in anchored.items()}
            )
        spans = fit[6] - fit[5], fit[7] - fit[6]
        assert min(spans) > 0
        signs.append(work_sign(squares, spans))
    assert signs == ([-1, 1] if two else [1])
    print(
        home % 1_000_000,
        arm,
        "motor bins",
        marks,
        "eligible reciprocal programmes",
        len(accepted),
        "radial velocity change signs",
        signs,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bank = M["load"](HERE / "books.json.gz")
    cut = M["load"](HERE / "cuts.json.gz")
    original = M["load"](HERE.parent / "books.json.gz")
    assert bank["14"] == bank["18"] and cut["14"] == cut["18"]
    for width, panel in bank.items():
        for arm, opening in panel["trials"].items():
            for h in opening["continuation"]:
                verify(panel, cut[width], original[width], arm, h)
    print("Both collar replays and all complete endpoint datings verified.")
