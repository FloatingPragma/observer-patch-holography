"""Test transfer of three normalized round trips to the earlier books."""

from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAUNCH = run_path(str(HERE.parent / "launch.py"))
REC, EDGE = LAUNCH["REC"], LAUNCH["EDGE"]
CLOSE = EDGE["CLOSE"]
R, Z, S = EDGE["R"], EDGE["Z"], EDGE["S"]
add, reduce_row = EDGE["add"], EDGE["reduce_row"]


def mix(*terms):
    assert sum(w for w, _ in terms) == 1 and min(w for w, _ in terms) >= 0
    return tuple(sum(w * t[i] for w, t in terms) for i in range(7))


def trial(key, panel, launch, corners, limit):
    pred, succ, rc, edges, cold = EDGE["expanded"](panel)
    basis = {}
    path, root = CLOSE["forest"](edges, basis)
    CLOSE["fit"](pred, succ, edges, path, root, signs=(0,))

    def g(u, i, j):
        a, b = rc[u, i], rc[u, j]
        assert a[1] < b[1] and root[a] == root[b]
        return add(path[b], path[a], -1)

    def check(form, n):
        assert not reduce_row(add(form, R, -n), basis)

    def rt(v):
        d = {(186, v): 1, (v, 186): 1}
        assert d.keys() <= {(a[0], b[0]) for a, b in edges}
        return d

    x, y = rt(149), rt(233)
    check(rt(145), 1)
    check(g(186, 7, 8), 1)
    check(add(g(186, 11, 12), x, -1), 2)
    check(g(233, 3, 5), 10)
    check(add(add(g(233, 4, 5), x, -1), y, -1), 2)
    q = g(233, 5, 6)
    if key == "B":
        check(add(add(add(add(x, q), g(145, 13, 14)), Z, -1), S, -1), 90)
        check(add(add(Z, g(56, 35, 36)), g(83, 21, 22)), 3)
        check(add(S, g(3, 161, 162)), 1)
    forms = [g(233, 2, 3), g(233, 3, 4), q, x, y, R, Z]

    def get(change, share=0):
        # Blend the weak assignment with a fraction 1/share of the equal-price fit.
        (dates,) = REC["common_dates"](pred, edges, cold, [change])
        assert all(d >= 0 for d in change.values())

        def value(form):
            return sum(c * F(change.get(e, 4), 8) for e, c in form.items())

        raw = tuple(map(value, forms))
        assert raw[5] == 1
        assert all(
            F(dates[rc[233, j]] - dates[rc[233, i]], 8) == r
            for (i, j), r in zip(((2, 3), (3, 4), (5, 6)), raw[:3], strict=True)
        )
        strict = F(1, share) if share else F(0)
        return mix(
            (1 - strict, raw), (strict, tuple(F(sum(f.values()), 2) for f in forms))
        )

    rows = {
        (m, k, z, s, n): get(d, n)
        for (m, k, z, s, n, _), d in launch.items()
        if n or (key == "B" and (m, k, z, s) in [(7, 50, 21, 7), (13, 80, 39, 13)])
    }
    if key == "A":
        late = {e: 4 * d for e, d in limit.items()}
        late[280, 233] = late.get((280, 233), 4) + 48
        late[233, 186] -= 48
        weak = mix(
            (F(12, 21), get(late)),
            (F(8, 21), get(corners[0, 3][-1, 0])),
            (F(1, 21), get(corners[3, 0][-1, 0])),
        )
        assert weak[3:5] == (0, F(6, 7))
        first = mix((F(8, 17), weak), (F(9, 17), rows[7, 50, 0, 0, 21]))
        second = rows[13, 80, 13, 0, 130]
        assert second[3:5] == (1, F(11, 13)) and second[6] == 1
    else:
        first = mix(
            (F(8, 11), rows[7, 50, 21, 7, 0]), (F(3, 11), rows[7, 50, 18, 4, 21])
        )
        second = rows[13, 80, 39, 13, 0]
        assert second[3:5] == (F(2, 13), F(22, 13))
        strict = rows[26, 160, 77, 25, 130]
        assert strict[:3] == second[:3] and strict[3:5] == (F(9, 130), F(231, 130))
    assert first[3:5] == (F(3, 7),) * 2
    for row, m, a, i, b in [(first, 7, 17, 5, 65), (second, 13, 32, 8, 122)]:
        assert row[:3] == tuple(F(10 * n, m) for n in (a, i, b))
        assert all(n % 3 == 2 for n in (a, i, m - i, b))
        assert abs(row[0] + row[1] - 30) == F(10, m)
        assert (row[3] + row[4]) / 2 == 4 - row[1] / 2
    print(key, "the first minimum attains 4/7. Second comparison", second[3:5])


def main():
    source = EDGE["TEST"]["R"]["LOOPS"]
    for name, digest in (
        ("source", "f37d7960d754e936199e81bd438d424fe2cd96d0bf601ba61ddf11486b86752b"),
        (
            "listener",
            "bc07894a9859948aa952ee97e005210f9cc8ecfc1738e63f0a5214dfaa78dd9c",
        ),
    ):
        assert sha256((source / (name + ".json.gz")).read_bytes()).hexdigest() == digest
    launch = LAUNCH["prices"]()
    corners = REC["certificates"]()
    limits, _ = run_path(str(HERE.parent / "phase" / "check.py"))["certificates"]()
    panels = list(EDGE["TEST"]["R"]["H"]["panels"]())
    assert len(panels) == 8
    for i in (2, 3, 6, 7):
        key = "AB"[i % 2]
        trial(key, panels[i], launch[key], corners[key], limits[key])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
