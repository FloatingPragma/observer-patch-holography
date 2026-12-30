"""Check finite clock bounds, two compatible waits, and the measured positions used."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "system.py"))
OPT = D["OPT"]
ROOT = D["ROOT"]
LO, HI = F(997, 1000), F(998, 1000)


def span(edges, certificate, first, last):
    net = Counter()
    weights = [F(0)] * 5
    some_strict = False
    for i, factor in certificate["dual"]:
        coef = F(factor)
        assert coef > 0
        a, b, w, strict = edges[i]
        net[b] += coef
        net[a] -= coef
        for j, v in enumerate(w):
            weights[j] += coef * v
        some_strict |= strict
    assert {u: v for u, v in net.items() if v} == {first: 1, last: -1}
    assert not any(weights[1:]) and -weights[0] == F(certificate["bound"])
    assert some_strict
    return -weights[0]


def fixed_constraints(clock, certificate, bounds):
    full, f = D["read"](clock=clock)
    system = D["fixed_example"](full, f)
    low = -span(system, certificate["earlier"], f[2], f[1])
    high = span(system, certificate["later"], f[1], f[2])
    assert (low, high) == bounds
    count = D["example"](full, f)
    for q in (LO, HI):
        p = (1, 1, F(1, 8), q / 8)
        for wait in (low, high):
            edges = [(a, b, w, False) for a, b, w, _ in count]
            D["eq"](edges, f[1], f[2], D["term"](0, wait))
            OPT["verify_dates"](edges, p)
        for ratio in (F(5, 4), F(2)):
            test = OPT["fixed_ratio"](count, f, ratio)
            dates = OPT["verify_dates"](test, p)
            a, b, c, e = (dates[k] for k in f)
            assert a == F(97, 32) and b == F(101, 32)
            assert e - c == p[3] and c - b == (ratio - q) / 8
    return low, high


def compare_two_outward_pulses():
    old = D["GET"](D["LEGS"] / "books.json.gz")["14"]
    run = old["trials"]["C3"]
    case = next(c for h, c in run["continuation"].items() if int(h) != 12)
    x, y, z = case["stations"]

    def read(label):
        return OPT["W"]["history"](
            run, case, case["shots"][label], old["roster"], label
        )

    _, marks_x, free = read("flight")
    _, marks_held, back = read("YX")
    _, _, across = read("YZ")
    free_issue, _ = free[0, x, y, 1]
    _, z_landing = free[0, y, z, 1]
    earlier, za = across[0, y, z, 1]
    later, xa = back[0, y, x, 1]
    assert za == z_landing

    def precedes(u, v):
        return u[:2] == v[:2] and len(u[2]) < len(v[2]) and v[2].startswith(u[2])

    assert earlier[0] == later[0] == y and precedes(earlier, later)
    x3 = next(u for u, j, k in marks_x if j == 0 and k == 3)
    x4 = next(u for u, j, k in marks_held if j == 0 and k == 4)
    assert precedes(x3, free_issue) and precedes(xa, x4)
    # Write Z_landing = Y_earlier + d(Y,Z), X_hears = Y_later + d(Y,X).
    # Thus S < X4-X3+d(Y,Z)-d(Y,X), without calibrating the return legs.
    return True


def main():
    assert compare_two_outward_pulses()
    cert = json.loads((HERE / "certificate.json").read_text())
    edges, f = D["read"](clock="original")
    ordered = OPT["clock_order_only"](edges)
    common = OPT["band"](edges, LO, HI)
    reach = OPT["bracket_motor_marks"](ordered)
    for i in range(2, 7):
        assert reach(("mark", 0, i), ("mark", 1, i))
        assert reach(("mark", 1, i), ("mark", 0, i + 1))
    assert reach(("mark", 0, 3), f[0]) and reach(f[3], ("mark", 0, 6))
    answer = {}
    for label, es, expected in (
        ("order", ordered, (F(3, 4), F(5, 4), F(4, 13), F(5, 2), 3, 1)),
        ("reciprocal", common, (F(3, 4), F(5, 4), F(3501, 5000), F(3, 2), 1, 1)),
    ):
        acquired = []
        group = cert[label]
        for axis in (1, 2):
            for sign in (-1, 1):
                cell = group[f"p{axis}/{sign}"]
                v = OPT["check_bound"](es, cell["dual"], axis, sign)
                assert v == F(cell["value"]) and any(es[i][-1] for i, _ in cell["dual"])
                acquired.append(v)
                if label == "order":
                    closed = [(a, b, w, False) for a, b, w, _ in es]
                    w = list(D["term"](axis, 1))
                    w[0] = -v
                    D["eq"](closed, ROOT, ROOT, tuple(w))
                    OPT["verify_dates"](closed, [F(n) for n in cell["limit"]])
        acquired.extend(
            (span(es, group["S"], f[0], f[3]), span(es, group["W"], f[1], f[2]))
        )
        assert tuple(acquired) == expected
        answer[label] = acquired[-2]
        print(label, "Y period, Z period, S and W strict upper bounds:", acquired)
    for label, system, given in (
        ("forward", D["forward_only"](edges, f), F(999, 500)),
        ("independent reciprocal", edges, F(2)),
    ):
        answer[label] = span(system, cert[label]["S"], f[0], f[3])
        assert answer[label] == given
    # Exact field ratio lies strictly in this enclosure. Interpolate complete
    # rational-date witnesses from both endpoints at fixed first transit.
    assert LO**2 < F(191, 192) < HI**2
    for clock, upper in (("doors", F(23, 32)), ("thirds", F(131, 192))):
        print(
            clock,
            "sharp open wait interval at the example graduation:",
            fixed_constraints(clock, cert[clock], (F(1, 64), upper)),
        )
    return answer


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
