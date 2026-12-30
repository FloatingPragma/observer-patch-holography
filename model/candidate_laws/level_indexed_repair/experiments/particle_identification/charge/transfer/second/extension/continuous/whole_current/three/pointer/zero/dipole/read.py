"""Read a two-component first moment on a bounded chart from holdings, doors and boundary payments."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "program.py"))
prior = p["prior"]
r = prior["r"]
past = r["past"]
chart = p["chart"]


def directions(survey):
    holds = {}
    hands = {}
    for u in p["panel"]:
        entries = bytes.fromhex(survey[u % 2].get(str(u), ""))
        holds[u] = sum(k < 3 for k in entries)
        assert holds[u] in (0, 1)
        hands[u] = next(k for k in bytes.fromhex(survey[2][str(u)]) if k < 3)
    return holds, hands


def meter(region, f, before, after, outer, reverse):
    changes = exit_work = income = 0
    for u in region:
        offsets = [0]
        for v in chart(u):
            offsets.append(offsets[-1] + f[u] - f[v])
        assert offsets[-1] == 0
        changes += (
            f[u] * (after[0][u] - before[0][u])
            + offsets[after[1][u]]
            - offsets[before[1][u]]
        )
    for u, raw in outer.items():
        for k in bytes.fromhex(raw):
            if k < 3:
                v = chart(u)[k]
                if v in region:
                    income += f[v]
            elif past["incoming"](u, reverse)[k - 3] in region:
                exit_work += f[u]
    return changes + exit_work - income, income


def components(mode, data):
    base = directions(data["blank"][1])
    result = {}
    errors = 0
    for name, (earlier, survey) in data.items():
        after = directions(survey)
        readings = []
        for radius in (4, 5):
            region = set.union(*p["layers"][: radius + 1])
            outer = {u: earlier.get(str(u), "") for u in p["layers"][radius + 1]}
            axes = (
                {u: 1 for u in p["xy"]},
                *({u: a[j] for u, a in p["xy"].items()} for j in (0, 1)),
            )
            reports = [
                meter(region, f, base, after, outer, mode == "opposite") for f in axes
            ]
            readings.append(tuple(x for x, _ in reports))
            if radius == 5 and any(y for _, y in reports):
                errors += 1
        assert readings[0] == readings[1]
        result[name] = readings[0]
    return result, errors


def replay(mode, data, baseline, original):
    start = past["start"](mode, baseline["launch"])
    for name, funds in p["menus"]().items():
        old, survey = data[name]
        if name in {"blank", "B/0", "U/0", "D/0", "C/0", "W/0"}:
            key = {
                "B/0": "B",
                "U/0": "u0",
                "D/0": "d0",
                "C/0": "one-C",
                "W/0": "one-second",
            }.get(name, name)
            assert old == original[key][0]
        after, _, _ = past["replay"](start, funds, old, mode == "opposite")
        for lane in (0, 1):
            donors = {u: 1 for u in p["panel"] if u % 2 == lane}
            past["replay"](after, donors, survey[lane], mode == "opposite", 2)
        past["replay"](
            after, dict.fromkeys(p["panel"], 2), survey[2], mode == "opposite", 2
        )


def main():
    data = r["load"](HERE / "books.json.gz")
    original = r["load"](HERE.parent / "books.json.gz")
    shots = r["load"](HERE.parents[1] / "parts.json.gz")
    assert data.keys() == original.keys() == shots.keys() and len(data) == 4
    two = run_path(str(HERE.parents[1] / "two.py"))
    channels = two["calibrate"]()
    for mode, cases in data.items():
        report, errors = components(mode, cases)
        assert cases.keys() == p["menus"]().keys() and errors > 0
        for k, f in p["menus"]().items():
            assert report[k] == (
                sum(f.values()),
                *(sum(v * p["xy"][u][j] for u, v in f.items()) for j in (0, 1)),
            )
        for n, (x, y, unit, residual) in enumerate(
            [(12, -6, 18, 0), (-3, 21, -24, 39), (-9, -15, 6, -39)]
        ):

            def diff(a, b):
                first = report[f"{a}/{n}"]
                second = report[f"{b}/{n}"]
                assert first[0] == second[0]
                return first[1] - second[1], first[2] - second[2]

            def price(key):
                old, survey = cases[f"{key}/{n}"]
                pair = []
                for read, period in zip(channels, (55, 144), strict=True):
                    opening, _ = read(cases["blank"][1][-1], {})
                    pos, returns = read(survey[-1], old)
                    pair.append((pos - opening - returns) % period)
                return two["join"](*pair)

            assert price("U") - price("B") == [2, -1, -1][n]
            assert price("D") - price("B") == -1
            assert price("W") - price("T") == [3, 0, 0][n]
            u, d = diff("U", "B"), diff("D", "B")
            assert u[0] * d[1] - u[1] * d[0] == -6
            assert 2 * u[0] * d[0] + u[0] * d[1] + u[1] * d[0] + 2 * u[1] * d[1] == 0

            def project(v):
                return 2 * v[0] - 5 * v[1]

            assert [project(v) for v in (u, d, diff("W", "T"), diff("2T", "side"))] == [
                x,
                y,
                unit,
                residual,
            ]
            if mode == "pulse":
                print(n, u, d, Fraction(x, unit), Fraction(y, unit), residual)
        replay(mode, cases, shots[mode], original[mode])
        print(mode, "radius-five inquiries with nonzero return correction", errors)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
