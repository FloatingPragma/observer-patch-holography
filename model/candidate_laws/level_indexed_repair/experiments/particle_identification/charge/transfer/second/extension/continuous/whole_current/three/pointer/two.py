"""Resolve a wrap of the five-worker pointer by measuring the four-worker pointer on the same books."""

from pathlib import Path
from runpy import run_path
from math import gcd

HERE = Path(__file__).resolve().parent
r = run_path(str(HERE / "read.py"))
chart, PATH, GAIN = r["chart"], r["PATH"], r["GAIN"]


def setup(n, period):
    strip = PATH[:n]
    exterior = {v for u in strip for v in chart(u) if v not in strip}
    assert all(r["working"](v) for v in exterior)
    # Derive the unit, ratios and closing modulus from a unit at C.
    weights = [0, 1]
    for _ in strip:
        weights.append(3 * weights[-1] - weights[-2])
    assert weights[-1] == period
    g = dict(zip(strip, weights[1:-1], strict=True))
    b = {}
    for u in strip:
        offsets = [0]
        for v in chart(u):
            offsets.append((offsets[-1] + g[u] - g.get(v, 0)) % period)
        assert offsets.pop() == 0
        b[u] = offsets

    def position(previous):
        return (
            sum(
                b[u][(chart(u).index(v) + 1) % 3]
                for u, v in zip(strip, previous, strict=True)
            )
            % period
        )

    def read(fresh, earlier):
        # Five workers receive the survey on a separate copy. Their first
        # paid doors are unchanged by any other payments before they issue.
        last = tuple(
            chart(u)[next(k for k in bytes.fromhex(fresh[str(u)]) if k < 3) - 1]
            for u in strip
        )
        incoming = sum(
            g.get(chart(u)[k], 0)
            for u in exterior
            for k in bytes.fromhex(earlier.get(str(u), ""))
            if k < 3
        )
        return position(last), incoming % period

    return strip, position, read


def calibrate():
    dial = r["calibration"]()
    readers = []
    for n, period in [(4, 55), (5, 144)]:
        strip, pos, read = setup(n, period)
        states = {s[:n] for s in dial}
        assert len(states) == period and {pos(s) for s in states} == set(range(period))
        for s in states:
            for j, g in enumerate(GAIN[:n]):
                last = dict(zip(strip, s, strict=True))
                u = strip[j]
                seen = set()
                while u in last:
                    key = (u, tuple(last.values()))
                    assert key not in seen
                    seen.add(key)
                    v = chart(u)[(chart(u).index(last[u]) + 1) % 3]
                    last[u] = v
                    u = v
                new = tuple(last.values())
                assert new in states and (pos(new) - pos(s)) % period == g
        if n == 5:
            assert len({(pos(s) - a) % period for s, a in dial.items()}) == 1
        readers.append(read)
    return readers


def join(a, b):
    return b + 144 * ((a - b) * pow(144, -1, 55) % 55)


def main():
    assert gcd(55, 144) == 1
    assert all(join(t % 55, t % 144) == t for t in range(55 * 144))
    short, long = calibrate()
    studies = run_path(str(HERE / "parts.py"))["programs"]
    for name, plans in [("books", r["p"]["programs"]), ("parts", studies)]:
        data = r["load"](HERE / (name + ".json.gz"))
        for mode, case in data.items():
            rows = case["rows"]
            assert rows.keys() == plans.keys()

            def measure(k):
                old, fresh, _ = rows[k]
                answers = []
                for period, get in ((55, short), (144, long)):
                    base, _ = get(rows["blank"][1], {})
                    final, entries = get(fresh, old)
                    answers.append((final - base - entries) % period)
                return tuple(answers)

            results = {k: measure(k) for k in rows}
            # Open the funding lists only for validation.
            for k, pair in results.items():
                cost = sum(
                    plans[k].get(u, 0) * g for u, g in zip(PATH, GAIN, strict=True)
                )
                assert sum(plans[k].get(u, 0) for u in PATH) <= 21
                assert 0 <= cost <= 1155 and join(*pair) == cost
            if name == "parts":
                assert results["one-second"] == (3, 3) and results["blank"] == (0, 0)
                assert results["one-middle"] == results["pooled-0"] == (8, 8)
                assert results["pooled-72"] == (42, 8)
                for label, expected in {
                    "u": [146, 50, 98],
                    "d": [143, 47, 95],
                    "ud": [289, 97, 193],
                    "uud": [435, 147, 291],
                    "udd": [432, 144, 288],
                }.items():
                    assert [join(*results[f"{label}{i}"]) for i in range(3)] == expected
                print(
                    mode,
                    [
                        results[k]
                        for k in (
                            "one-second",
                            "uud0",
                            "uud1",
                            "uud2",
                            "blank",
                            "udd0",
                            "udd1",
                            "udd2",
                        )
                    ],
                )

    # No exact additive integer third-unit scale for all of the proposed
    # raw equalities, even allowing any number of turns per inlet.
    def vector(name):
        return tuple(studies[name].get(u, 0) for u in PATH)

    assert tuple(
        2 * d - u for d, u in zip(vector("d0"), vector("u0"), strict=True)
    ) == (1, 0, -1, 7, 0)
    assert (2 * (-1) - 2 - 1 + 8) % 7 != 0
    # Removing the exact middle comparison restores one consistent lift.
    signed = (1, 3, 152, 21, -89)
    assert tuple(i % 144 for i in signed) == GAIN

    def value(k):
        return sum(i * j for i, j in zip(signed, vector(k), strict=True))

    assert [
        value(k) for k in ("u0", "d0", "uud0", "udd0", "pooled-0", "one-middle")
    ] == [2, -1, 3, 0, 8, 152]
    print(
        "Both scales checked on 312 preparations. An exact common integer lift of the stated equalities fails."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
