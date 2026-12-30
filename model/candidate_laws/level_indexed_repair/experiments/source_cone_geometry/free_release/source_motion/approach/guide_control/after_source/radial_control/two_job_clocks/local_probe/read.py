"""Audit the paid timing records and certify the remaining freedom in their dates."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
OPT = OLD["LAB"]["OPT"]
SOLVE = run_path(str(HERE.parent / "bounds.py"))
load = OLD["load"]
SCIENCE = ("P", "Y", "turn", "O")


def histories(panel, reference):
    chart = panel["roster"]
    rows = []
    for guide, sources in panel["trials"].items():
        for occupied, book in sources.items():
            events, tickets, order = OPT["books"](book["prior"], book["words"], chart)
            control = reference["trials"][guide][occupied]["trials"]["15/2"]
            for stage in ("opening", "closing"):
                assert book[f"{stage}_bids"] == control[stage]
            control = control["timing"]
            prior_events, prior_tickets, _ = OPT["books"](
                control["prior"], control["words"], reference["roster"]
            )
            previous = OPT["ordinary"](
                15,
                prior_tickets,
                {u for u in prior_tickets if u[0] in control["drivers"]},
            )
            motors = set(book["drivers"])
            issues = {u for u in tickets if u[0] in motors}
            path = OPT["ordinary"](15, tickets, issues)
            assert [(u[0], v[0]) for u, v in path] == [
                (u[0], v[0]) for u, v in previous
            ]
            changed = [
                (i, events[u] // 8, prior_events[a] // 8)
                for i, ((u, v), (a, b)) in enumerate(zip(path, previous, strict=True))
                if (events[u], events[v]) != (prior_events[a], prior_events[b])
            ]
            assert changed == (
                [(10, 15, 7)] if (guide, occupied) == ("bypass", "1") else []
            )
            assert set(tickets) == issues | {u for u, v in path}
            assert len(motors) == 5 and len(issues) == 5 * 57
            (p, y), (turn, stop) = path[-2:]
            anchors = {}
            for motor in motors:
                paid = sorted(u for u in issues if u[0] == motor)
                first_door = chart[str(motor)]["doors"][0]
                first = next(
                    i for i, u in enumerate(paid) if tickets[u][0] == first_door
                )
                assert len(paid) == 57
                for i, u in enumerate(paid):
                    anchors[u] = (
                        ("issue", guide, occupied, motor),
                        1 + F(i - first, 3),
                    )

            # Keep both local Y streams and P's clock comparable among preparations.
            # All other clock phases are separate per preparation, including the issues at O.
            new_motor = book["drivers"][-1]
            original = [(int(site), payer) for site, payer in book["clocks"].items()]
            for site, payer in [*original, (y[0], new_motor)]:
                ticks = sorted(
                    v for u, v in tickets.items() if (u[0], v[0]) == (payer, site)
                )
                assert len(ticks) == 19
                clock = ("receive", site, payer)
                if site not in (p[0], y[0]):
                    clock += (guide, occupied)
                for i, u in enumerate(ticks, 1):
                    assert u not in anchors
                    anchors[u] = (clock, i)

            old_motor = book["clocks"][str(y[0])]
            pilot_sites = (old_motor, new_motor)
            marks = sorted(
                (v, u)
                for u, v in tickets.items()
                if v[0] == y[0] and u[0] in pilot_sites
            )
            assert [u[0] for v, u in marks] == list(pilot_sites) * 19
            inside = [(v, u) for v, u in marks if y[1] < v[1] < turn[1]]
            assert [u[0] for v, u in inside] == list(pilot_sites)
            assert turn[1] == y[1] + 3 and [v[1] for v, u in inside] == [
                y[1] + 1,
                y[1] + 2,
            ]
            assert [anchors[v][1] for v, u in inside] == (
                [9, 9] if occupied == "0" else [8, 8]
            )
            # This mark links the detector's pilot to its own later science detection via Y.
            (sent,) = [u for v, u in inside if u[0] == stop[0]]
            other = sorted(
                u for u in issues if u[0] == stop[0] and sent[1] < u[1] < stop[1]
            )
            assert (
                len(other)
                == {
                    ("ring", "0"): 2,
                    ("ring", "1"): 1,
                    ("bypass", "0"): 0,
                    ("bypass", "1"): 1,
                }[guide, occupied]
            )
            if occupied == "0":
                assert sent[0] == new_motor and events[sent] // 8 == 5
                next_issue = min(
                    u for u in issues if u[0] == stop[0] and u[1] > stop[1]
                )
                assert anchors[next_issue][1] - anchors[sent][1] == (
                    F(1) if guide == "ring" else F(1, 3)
                )
                if guide == "ring":
                    assert anchors[other[-1]][1] - anchors[sent][1] == F(2, 3)
            if guide == "ring":
                for node, name in zip((p, y, turn, stop), SCIENCE, strict=True):
                    assert node not in anchors
                    anchors[node] = ((occupied == "1", name), 0)
            rows.append((order, anchors))
    return rows, (("receive", y[0], old_motor), ("receive", y[0], new_motor))


def at_least(edges, key, duration):
    edges[key] = max(edges.get(key, duration), duration)


def ratio_envelope(min_leg, excess_total, max_leg):
    # s is vacant total, t is occupied total.  t <= s+D, v_occ <= min(t,K),
    # s >= x and v_vac >= x. Below s=K-D the bound (s+D)^2/(sx) is convex
    # in s. Above K-D the bound K(1+D/s)/x decreases.
    x, d, k = min_leg, excess_total, max_leg
    assert 0 < x <= k - d and d >= 0
    return max((x + d) ** 2 / x**2, k**2 / ((k - d) * x))


def check_bounds(rows, clocks):
    plain = SOLVE["constraints"](rows, F(0))
    # The F->Y, O->Y streams are independently dated. Only an explicit
    # lower bound on their relative phase establishes their separation.
    for spacing in (F(0), F(1, 39), F(1, 2)):
        edges = dict(plain)
        at_least(edges, clocks, spacing)
        paths = SOLVE["closure"](edges)
        assert paths
        assert paths[(False, "Y"), (False, "O")] >= spacing
        assert paths[(True, "O"), (True, "Y")] >= -F(5, 3) + spacing
        assert paths[(True, "O"), (False, "O")] >= F(1, 3) + spacing
        assert paths[(False, "P"), (True, "P")] >= -1
        if spacing == 0:
            assert ratio_envelope(F(1, 37), F(2, 3), F(5, 3)) == F(5929, 9)
        else:
            assert ratio_envelope(spacing, F(2, 3) - spacing, F(5, 3) - spacing) <= 676
    # A constant half-period offset, including strict dates for each archived event,
    # is a feasible calibration. The tallies alone leave other offsets feasible.
    epsilon = F(1, 65536)
    strict = SOLVE["constraints"](rows, epsilon)
    at_least(strict, clocks, F(1, 2))
    at_least(strict, clocks[::-1], -F(1, 2))
    assert SOLVE["closure"](strict)


def alternative_dates(rows):
    eps = F(1, 65536)
    merged = {}
    witnesses = []
    for ratio in (1, 1024):
        account = []
        for order, anchors in rows:
            named = {}
            for event, (clock, date) in anchors.items():
                if isinstance(clock[0], bool):  # science, independent in each account
                    clock = (ratio, *clock)
                named[event] = clock, date
            account.append((order, named))
        edges = SOLVE["constraints"](account, eps)
        for occ in (False, True):
            for source, duration in (
                ("P", F(5, 4)),
                ("Y", F(3, 4) if occ else F(3, 4 * ratio)),
            ):
                a, b = (ratio, occ, source), (ratio, occ, "O")
                at_least(edges, (a, b), duration)
                at_least(edges, (b, a), -duration)
        for key, value in edges.items():
            at_least(merged, key, value)
        witnesses.append(account)
    paths = SOLVE["closure"](merged)
    assert paths
    phases = {
        j: max(0, *(v for (i, k), v in paths.items() if k == j))
        for j in {k for i, k in paths}
    }
    assert all(phases[b] - phases[a] >= w for (a, b), w in merged.items())
    for account in witnesses:
        SOLVE["replay"](account, phases, eps)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    reference = load(HERE.parent / "clocked.json.gz")
    for width, panel in data.items():
        rows, clocks = histories(panel, reference[width])
        check_bounds(rows, clocks)
        alternative_dates(rows)
        print(
            f"Width {width}: two paid Y marks. The vacant detector brackets 2 versus 0 later issues."
        )
    print(
        "Clock models agree on every timing phase and admit ratios 1 and 1,024. "
        "A 1/39-period minimum Y mark separation bounds the ratio by 676."
    )
