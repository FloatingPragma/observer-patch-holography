"""Use the *next measured motor receipts* to bound travel and handling separately."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
METRIC = run_path(str(HERE.parent / "reciprocal.py"))
PREFIX = METRIC["PREFIX"]
ORDER = PREFIX["R"]


def constraints(shot, chart, h, r, mh, mr):
    # H motor turn i is dated i; remote turn j is dated o+q*j. The two
    # science legs alone share a positive duration d. Let A, B be their
    # respective arrival dates. Thus their issue dates are A-d and B-d.
    edge = (h, r)
    frames = [{"words": shot["words"]}]
    _, _, topo, parents, _ = ORDER["clock_order"](frames, chart, edge)
    site, pairs, _ = PREFIX["streams"](frames, chart, edge)
    tickets = METRIC["echo_tickets"](frames, chart, edge)
    dates = {}  # coefficient order: constant, q, o, d, A, B
    for node, (_, t, receive, _) in site.items():
        if receive and t[1:3] == (mh, h):
            dates[node] = (t[-1], 0, 0, 0, 0, 0)
        elif receive and t[1:3] == (mr, r):
            dates[node] = (0, t[-1], 1, 0, 0, 0)
    for t in tickets:
        at_r = int(t[1] == h)
        for side, lag in (("send", -1), ("receive", 0)):
            dates[pairs[t][side][0]] = (0, 0, 0, lag, at_r, 1 - at_r)
    # Only comparable anchored events constrain the fit. The finite remaining
    # nodes can be strictly interpolated in the gaps. All drains retain order.
    known = {}
    forms = [(0, 1, 0, 0, 0, 0), (0, 0, 0, 1, 0, 0)]
    for node in topo:
        previous = set()
        for parent in parents[node]:
            previous.update(known[parent])
            if parent in dates:
                previous.add(parent)
        known[node] = previous
        if node in dates:
            forms.extend(
                tuple(a - b for a, b in zip(dates[node], dates[j], strict=True))
                for j in previous
            )
    return PREFIX["reduce_forms"](forms), (topo, parents, dates)


def fixed_dwell(forms, q, o, d):
    # B=A+d+w, with w the interval from remote receipt to remote reply.
    reduced = [
        (c + a * q + b * o + (k + y) * d, x + y, y) for c, a, b, k, x, y in forms
    ]
    reduced = PREFIX["eliminate"](reduced, 1)
    assert all(c > 0 or w != 0 for c, _, w in reduced)
    return (
        max(-F(c, w) for c, _, w in reduced if w > 0),
        min(-F(c, w) for c, _, w in reduced if w < 0),
    )


def main():
    panels = READ["load"](HERE / "bracket.json.gz")
    assert panels["14"] == panels["18"]
    # One relative motor rate, origin and reciprocal transit shared across
    # edges and source preparations. Each individual echo has its own A,B.
    for width, panel in panels.items():
        common = []
        for arm, trial in panel["trials"].items():
            app = trial["continuation"]
            for key in ("T1", "X0", "X1"):
                m = app["series"][key]
                shot = m["shots"]["bracket"]
                f, (top, parents, dates) = constraints(
                    shot, panel["roster"], app["h"], m["r"], app["mh"], m["mr"]
                )
                common.extend(
                    x[:4] for x in PREFIX["eliminate"](PREFIX["eliminate"](f, 4), 5)
                )
                d = F(1, 8)
                if key == "T1":
                    heard = F(57, 16)
                    dwell = (1, F(11, 4))
                elif arm == "C3":
                    heard = F(41, 16)
                    dwell = (0, F(7, 4))
                else:
                    heard = F(73, 16)
                    dwell = (2, F(15, 4))
                # The issuing time is the receiving time minus d. The very same
                # clock and transit date both legs on every accepted preparation.
                model = (1, 1, 0, d, F(25, 16), heard)
                assert all(
                    sum(a * b for a, b in zip(x, model, strict=True)) > 0 for x in f
                )
                fixed = {
                    k: sum(a * b for a, b in zip(x, model, strict=True))
                    for k, x in dates.items()
                }
                ORDER["extend_dates"](top, parents, fixed)
                assert fixed_dwell(f, 1, 0, d) == dwell
        f = PREFIX["reduce_forms"](common)
        bounds = [METRIC["project"](f, i) for i in (1, 2, 3)]
        assert bounds == [(F(1, 3), 2), (-3, 2), (0, 1)]
        at_unit = [(c + a, 0, b, k) for c, a, b, k in f]
        assert METRIC["project"](at_unit, 3) == (0, 1)
        print(
            width,
            "common motor rate, origin and single-leg time (open marginals)",
            bounds,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
