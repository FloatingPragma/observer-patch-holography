"""Check a stock clock funded at O by K's continuously delivered marks."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
OPT, SOLVE, load = BASE["OPT"], BASE["SOLVE"], BASE["load"]


def histories(panel, ref, variant, mark, *, scan=None):
    rows = []
    records = []
    for guide in ("bypass", "ring"):
        for occ in ("0", "1"):
            study = panel["trials"][guide][occ]
            b = study["runs"][f"{variant}/{mark}"]
            chart = panel["roster"]
            events, tickets, order = OPT["books"](b["prior"], b["words"], chart)
            motors = set(study["drivers"])
            o = study["drivers"][-1]
            (y,) = [j for j in chart[str(o)]["doors"] if j % 10**6 == 788051]
            p = 12
            allpilots = {u for u in tickets if u[0] in motors}
            ys = sorted(u for u in tickets if u[0] == y)
            aux = set(ys[1:])
            path = OPT["ordinary"](15, tickets, allpilots | aux)
            assert set(tickets) == allpilots | aux | {u for u, v in path}
            prior = ref["trials"][guide][occ]
            e, t, _ = OPT["books"](prior["prior"], prior["words"], ref["roster"])
            ctl = OPT["ordinary"](15, t, {u for u in t if u[0] in motors})
            assert [(u[0], v[0]) for u, v in path] == [(u[0], v[0]) for u, v in ctl]
            delta = [
                (i, events[u] // 8, e[a] // 8)
                for i, ((u, v), (a, b0)) in enumerate(zip(path, ctl, strict=True))
                if (events[u], events[v]) != (e[a], e[b0])
            ]
            if scan is None:
                assert not delta
            assert b["grants"] == study["runs"][f"withheld/{mark}"]["grants"]
            assert (
                b["opening"] == prior["opening_bids"]
                and b["closing"] == prior["closing_bids"]
            )
            deltaT = F(len(study["pattern"]), sum(study["pattern"]))
            anchors = {}
            clock_payments = sorted(
                v
                for u, v in tickets.items()
                if u[0] == study["clocks"][str(o)] and v[0] == o
            )
            assert len(clock_payments) == 27
            o_issues = sorted(u for u in allpilots if u[0] == o)
            assert len(o_issues) == 72
            assert [
                sum(a < u and (end is None or u < end) for u in o_issues)
                for a, end in zip(
                    clock_payments, [*clock_payments[1:], None], strict=True
                )
            ] == [2, 3, 3] * 9
            for j in motors:
                ii = sorted(u for u in allpilots if u[0] == j)
                offset = next(
                    i
                    for i, u in enumerate(ii)
                    if tickets[u][0] == chart[str(j)]["doors"][0]
                )
                for i, u in enumerate(ii):
                    anchors[u] = (
                        ("issue", guide, occ, j),
                        (i - offset) * (deltaT if j == o else F(1, 3)),
                    )
            for site, payer in [(int(s), j) for s, j in study["clocks"].items()] + [
                (y, o)
            ]:
                ticks = sorted(
                    v for u, v in tickets.items() if (u[0], v[0]) == (payer, site)
                )
                g = ("receive", site, payer)
                if site not in (p, y):
                    g += (guide, occ)
                for i, n in enumerate(ticks, 1):
                    anchors[n] = (g, i * (3 * deltaT if payer == o else 1))
            for node, name in zip(
                (*path[-2], *path[-1]), ("P", "Y", "turn", "O"), strict=True
            ):
                if guide == "ring":
                    anchors[node] = ((occ == "1", name), 0)
            # Same-payer profiles at O and at Y. Count O issues in each associated return.
            marks = sorted(
                (u, v) for u, v in tickets.items() if u[0] == o and v[0] == y
            )
            launch, calibration = marks[mark - 1]
            ret = [tickets[u] for u in aux if tickets[u][0] == o]
            assert len(ret) == (variant == "echo")
            late_count = (
                sum(u[0] == o and launch < u < ret[0] for u in allpilots)
                if ret
                else None
            )
            inside = [
                (i, u, v)
                for i, (u, v) in enumerate(marks, 1)
                if path[-2][1] < v < ys[0]
            ]
            count = None
            if inside and path[-1][1][0] == o:
                cut, earlier, _ = inside[0]
                count = sum(u[0] == o and earlier < u < path[-1][1] for u in allpilots)
            if scan is not None:
                inside_events = sorted(
                    (v, u[0])
                    for u, v in tickets.items()
                    if v[0] == y and path[-2][1] < v < ys[0]
                )
                scan[guide, occ] = (
                    [j % 10**6 for _, j in inside_events],
                    [(k, v[1]) for k, u, v in inside],
                    count,
                    delta,
                )
            if scan is None and (guide, occ) == ("ring", "0"):
                assert len(inside) == 1 and inside[0][0] == 7 and count == 2
                assert late_count == (
                    {14: 0, 15: 2, 16: 2, 17: 1, 18: 1, 22: 0}[mark]
                    if variant == "echo"
                    else None
                )
            if variant == "echo":
                (returned,) = ret
                assert calibration < max(aux) and tickets[max(aux)] == returned
            records.append(late_count)
            rows.append((order, anchors))
    return rows, records


def graduated(rows, *, repeating=False, fine_peers=False):
    output = []
    for trial, (order, anchors) in enumerate(rows):
        fixed = {}
        for event, (clock, date) in anchors.items():
            if clock[0] == "issue":
                if clock[-1] % 10**6 != 788060:
                    # A named outlet is one paid mark per complete turn.
                    if not fine_peers and date.denominator != 1:
                        continue
                elif repeating:
                    index = int(date * F(8, 3))
                    clock = (*clock, index % 8)
                    date = 3 * (index // 8)
            if clock[0] == "receive" and clock[2] % 10**6 == 788060:
                # The first O→Y mark can occur at different K phases in each preparation.
                clock = (*clock, trial)
                if repeating:
                    index = int(date * F(8, 9))
                    clock = (*clock, index % 8)
                    date = 9 * (index // 8)
            fixed[event] = clock, date
        output.append((order, fixed))
    return output


def verify_dates(rows, edges):
    paths = SOLVE["closure"](edges)
    assert paths
    phases = {
        j: max(0, *(value for (_, k), value in paths.items() if k == j))
        for j in {k for _, k in paths}
    }
    assert all(phases[b] - phases[a] >= value for (a, b), value in edges.items())
    SOLVE["replay"](rows, phases, F(1, 65536))


def certify(panel, reference):
    marks = (14, 15, 16, 17, 18, 22)
    bundles = []
    for mark in marks:
        for variant in ("echo", "withheld"):
            rows, counts = histories(panel, reference, variant, mark)
            if mark == 14 and variant == "echo":
                forecast = counts
            if mark == 22 and variant == "echo":
                assert counts == forecast
            bundles.append(rows)
    at_least = BASE["at_least"]
    ratio_bound = BASE["ratio_envelope"]

    def comparisons(books, x, cap, lead):
        paths = SOLVE["closure"](SOLVE["constraints"](books, 0))
        assert paths
        assert paths[(False, "Y"), (False, "O")] >= x
        assert paths[(True, "O"), (True, "Y")] >= -cap
        assert paths[(True, "O"), (False, "O")] >= lead
        assert paths[(False, "P"), (True, "P")] >= -1

    # Check both the original mark and the later reserved return on their own.
    for rows in (bundles[0], bundles[-2]):
        comparisons(graduated(rows), F(5, 8), F(9, 8), F(5, 8))
    assert ratio_bound(F(5, 8), F(3, 8), F(9, 8)) == F(27, 10)
    dated = [item for branch in bundles for item in graduated(branch)]
    verify_dates(dated, SOLVE["constraints"](dated, F(1, 65536)))
    # Giving every other motor fine third-turn issues adds a failed calibration.
    assert (
        SOLVE["closure"](
            SOLVE["constraints"](graduated(bundles[0], fine_peers=True), F(1, 65536))
        )
        is None
    )

    # Keep periodic repeats but allow the positions inside a pattern to vary.
    # The full journal order is preserved, including all paid returns.
    weak = [item for branch in bundles for item in graduated(branch, repeating=True)]
    comparisons(weak, 0, 2, 0)
    assert ratio_bound(F(1, 25), 1, 2) == 676
    edges = SOLVE["constraints"](weak, F(1, 65536))
    for ratio in (1, 1024):
        witness = dict(edges)
        for occ in (True, False):
            for start, d in (
                ("P", F(1, 2)),
                ("Y", F(1, 4) if occ else F(1, 4 * ratio)),
            ):
                a, b = (occ, start), (occ, "O")
                at_least(witness, (a, b), d)
                at_least(witness, (b, a), -d)
        verify_dates(weak, witness)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "meter.json.gz")
    refs = load(HERE.parent / "books.json.gz")
    for width, panel in data.items():
        certify(panel, refs[width])
        print(
            f"Width {width}: held return reproduced; common graduations give ratio ≤ 27/10. "
            "A repeating clock pattern alone admits 1,024."
        )
