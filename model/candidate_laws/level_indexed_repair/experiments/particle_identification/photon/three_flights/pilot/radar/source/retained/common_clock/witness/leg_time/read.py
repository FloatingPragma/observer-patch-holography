"""Test two clocks' shared propagation scale against signed payments and optical ranges."""

from fractions import Fraction as Q
from itertools import pairwise
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
EXP = next(p for p in HERE.parents if p.name == "experiments")
TRAIN = EXP / "collective_current/phase_transport/radiated_phase/crest_clocks/third"
FAR = run_path(str(TRAIN / "on_ticket/common.py"))
LOCAL = run_path(str(HERE.parents[1] / "read.py"))
SOURCE = HERE.parents[2]
J = run_path(str(SOURCE / "joint_calibration/read.py"))
F, R, P = FAR["F"], FAR["R"], FAR["P"]
load = FAR["load"]


def tagged():
    cases = load(TRAIN / "on_ticket/survey.json.gz")
    apertures = load(TRAIN / "on_ticket/aperture.json.gz")
    panel = {F: P, R: F}
    checked = 0
    for name, row in cases.items():
        rev, gap, arm, wait = name.split("/")
        if arm == "blank" or wait == "plain":
            continue
        FAR["blind"](row, wait)
        ev = FAR["decode"](row, row["cuts"]["zero"])
        words = FAR["directions"](ev)
        if (gap, arm, wait) == ("2", "three", "prompt"):

            def date(home, peer, mask):
                stop = next(
                    j for j, (v, ink) in enumerate(ev[home]) if v == peer and ink & mask
                )
                return words[home][: stop + 1].count(-panel[home])

            assert [date(F, R, k) for k in (1, 2)] == [8, 10]
            assert [date(R, -F, k) for k in (1, 2)] == [8, 10]
            assert date(R, F, 4) == 9 and date(F, -R, 4) == 9
            assert words[F].count(-P) >= 10
        # Weak assignments at the two endpoints and a strict interior point.
        # The clock dates use eighths of an F period.
        for leg in (0, 2, 4):
            pins = FAR["anchors"](ev, leg)
            if leg == 4:
                for u, j in pins:
                    if (u == R and words[u][j] == F) or (u == F and words[u][j] == -R):
                        pins[u, j] -= 1
            _, slack = FAR["C"]["precedences"](words, panel, pins)
            assert slack == (1 if leg == 2 else 0)
        survey = cases[f"{rev}/{gap}/{arm}/period"]
        assert FAR["strip"](row["cuts"]["zero"]) == FAR["strip"](survey["cuts"]["zero"])
        assert survey["chart"] == row["chart"]
        chart = {int(u): v for u, v in survey["chart"].items()}
        table = FAR["WORK"]["table"](
            {"books": survey["cuts"]}, FAR["SITES"], chart, -1, 96
        )
        assert table[F, R] == Q(193, 288)
        if arm == "three":
            pair = apertures[name]["pair"]
            chart = {int(u): v for u, v in pair["chart"].items()}
            assert FAR["WORK"]["table"](pair, (F, R), chart, -1, 96)[F, R] == Q(1, 2)
        checked += 1
    assert checked == 16


def root(q):
    assert q > 0
    scale = 10**12
    floor = isqrt(q.numerator * scale**2 // q.denominator)
    return Q(floor, scale), Q(floor + 1, scale)


def squares(bids, path):
    issues = {u: J["survey_counts"](bids[str(u)]) for u in set(path)}
    return [
        Q(issues[u][u] + issues[v][v] - issues[u][v] - issues[v][u], 288)
        for u, v in pairwise(path)
    ]


def path_bounds(bids, path):
    return tuple(map(sum, zip(*(root(q) for q in squares(bids, path)), strict=True)))


def local():
    purchases = load(HERE / "bond.json.gz")
    standards = load(LOCAL["HERE"] / "aperture.json.gz")
    assert purchases.keys() == standards.keys() and len(standards) == 16
    measured = set()
    for key, arms in purchases.items():
        bare, dates = LOCAL["strip"](standards[key]["local"])
        assert LOCAL["R"]["free_path"](bare, 1950) == [1950, 1947, 1950]
        assert dates[1950] == [2, 3]
        assert all(not arm["None"] for arm in arms.values())
        assert squares(arms["pair"], [1950, 1947]) == [Q(1, 2)]
        measured.update(squares(arms["unrestricted"], [1950, 1947]))
    return measured


def anchors():
    guide = load(SOURCE / "guide.json.gz")
    optical = load(SOURCE / "off_path.json.gz")
    calibration = load(SOURCE / "joint_calibration/books.json.gz")

    def standard(sector):
        key = f"{sector}/1/vacant/2/0"
        path = J["surveyed_path"](guide[key], sector, 1)
        survey = calibration[f"{sector}/1/vacant"]["ruler"]
        bounds = path_bounds({str(u): survey[f"{u}/96"] for u in path}, path)
        return J["R"]["decode"](optical[key], key, False)[0][1], bounds

    t1, (a, b) = standard(2)
    t2, (c, d) = standard(4)
    assert t2 - t1 == 4
    return t2 - t1, (c - b, d - a)


def held():
    phase = load(HERE.parent / "phase.json.gz")
    books = load(HERE / "held.json.gz")
    constraints = {}
    for key, bids in books.items():
        record = phase["-1/" + key]
        path = LOCAL["R"]["free_path"](record["bare"], 1950)
        assert path[-1] == 1950
        seen = set()
        for group in record["cross"].values():
            for pages in group["shots"].values():
                log, _ = LOCAL["signed"](pages, False)
                tape = log[1950]
                emit = next(
                    j for j, (s, p, _) in enumerate(tape) if s == "out" and p == 1947
                )
                end = next(
                    j for j, (s, p, _) in enumerate(tape) if s == "in" and p == 1949
                )
                seen.add(
                    sum(s == "in" and p == 1945 for s, p, _ in tape[emit + 1 : end])
                )
        (t,) = seen
        constraints["held " + key] = (t, *path_bounds(bids, path))
    assert len(constraints) == 8
    return constraints


def bounds(constraints, leg_min, leg_max):
    half = Q(1, 2)
    lowers = [(t - half) / b for t, a, b in constraints.values()]
    uppers = [(t + half) / a for t, a, b in constraints.values()]
    low = max((t - half) / a for t, a, b in constraints.values())
    high = min((t + half) / b for t, a, b in constraints.values())
    assert high > half / leg_min and low < half / leg_max
    print("Common scale lower boundary", float(max(lowers)), float(low))
    print(
        "Binding loop",
        max(constraints, key=lambda k: (constraints[k][0] - half) / constraints[k][1]),
    )
    print("Sharp crest ceiling", float(half / leg_max), float(half / leg_min))
    print("Coarse upper without crest", float(high), float(min(uppers)))
    worst = max(t - b * half / leg_min for t, a, b in constraints.values())
    print("Lower bound on worst residual", float(worst))
    assert worst > Q(15218, 100000)
    assert 0 < 1 - 2 * max(lowers) * leg_min < Q(146, 10000)
    return max(lowers), low


def main():
    tagged()
    local_prices = local()
    print("Unrestricted local bond squares", sorted(local_prices))
    delta, (lo, hi) = anchors()
    slope_low, slope_high = delta / hi, delta / lo
    leg_min, leg_max = root(Q(193, 288))
    print("Optical slope", float(slope_low), float(slope_high))
    predicted = (leg_min * slope_low, leg_max * slope_high)
    assert predicted[0] > Q(1, 2)
    print("Crest predicted leg", *map(float, predicted))
    data = load(TRAIN / "echo/aperture/common.json.gz")
    routes, times = LOCAL["clock_readings"](load(LOCAL["HERE"] / "clocks.json.gz"))
    assert data.keys() == routes.keys()
    constraints = {"optical difference": (delta, lo, hi)}
    for key, path in routes.items():
        constraints[key] = (times[key], *path_bounds(data[key], path))
    # A common per-relay wait cannot restore the propagation conversion.
    t, _, length = constraints["4/2/189"]
    assert len(routes["4/2/189"]) == 49 and length < Q(39045, 1000) and t == 24
    assert max(Q(40, 1) / Q(24, 5), Q(47, 5)) < t - Q(1, 2)
    for price in local_prices:
        a, b = root(price)
        constraints[str(price)] = (1, 2 * a, 2 * b)
    # Each of the measured totals gets one half-period bin.
    # Even allowing arbitrary phases at both endpoints, the measured
    # 24-mark duration is greater than 23 periods.
    for distance, turns, ceiling in ((Q(24, 5), 5, 203948), (16, 19, 61222)):
        assert length / distance < Q(47, turns)
        print(
            "Period ratio bound",
            Q(47, 23 * turns),
            "minimum guide waits at equal periods",
            float(23 - Q(ceiling, 10**6) * length),
        )
    previous = bounds(constraints, leg_min, leg_max)
    additional = held()
    assert bounds(constraints | additional, leg_min, leg_max) == previous
    for k, (t, a, b) in additional.items():
        print(k, t, round(float(a), 7), round(float(t - a * slope_low), 6))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
