"""Nested prompt returns in the exterior balance trials. Standard library only."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


def oblique_control():
    # Third coordinate is the coefficient of sqrt(7) in the physical y component.
    def reverse(v):
        t, x, y = v
        return t, -x, -y

    def plus(a, b):
        return tuple(u + v for u, v in zip(a, b, strict=True))

    def minus(a, b):
        return tuple(u - v for u, v in zip(a, b, strict=True))

    def unit(v):
        t, x, y = v
        return t > 0 and t * t - x * x - 7 * y * y == 1

    Y = (1, 0, 0)
    P = (F(5, 3), 1, F(1, 3))
    Q = (F(13, 5), F(12, 5), 0)
    S, R = map(reverse, (P, Q))
    U, V = minus(plus(Q, Y), P), minus(plus(R, Y), S)
    assert all(unit(v) for v in (P, Q, R, S, U, V, Y))
    assert U != Y != V and P != Y != S and P != Q and R != S
    assert plus(P, U) == plus(Q, Y) and plus(R, Y) == plus(S, V)
    # One proper unit per probe leg. B and A both coast at rest between visits.
    assert plus(Q, R) == (F(26, 5), 0, 0)
    assert plus(plus(P, Q), plus(R, S)) == (F(128, 15), 0, 0)


def check(folder=Path(__file__).resolve().parent.parent):
    recoil = run_path(str(folder / "read.py"))
    recoil["check"]()
    balance = recoil["BALANCE"]
    archived = recoil["archived"]
    plain = archived(
        folder.parents[1],
        "e0e5d42fcb52c34e6537d11a69372803c9f2d55ea763ddd43a52aec020b4240d",
    )
    assay = archived(
        folder.parent,
        "95f35da59d2d07ff8d0598784bbf31f233fbc734e5ce956e665a663deff342c2",
    )
    roster = {int(u): v for u, v in {**plain["enrolled"], **assay["roster"]}.items()}
    sink = balance["B"]["F"]["F"]["PRIOR"]["input_opening"]()[3]
    counts = Counter()
    distinct = {}
    for label, arms in assay["cuts"].items():
        for arm, branch in arms.items():
            for home, trial in branch["probes"].items():
                trip, _ = balance["B"]["ROUTE"](int(home), trial["books"], roster, sink)
                windows = {}
                for i in range(len(trip) - 4):
                    a, b, c, d, e = trip[i : i + 5]
                    if a == e and b == d and len({a, b, c}) == 3:
                        windows[i] = (a, b, c)
                assert windows
                counts[len(windows)] += 1
                distinct[tuple(trip)] = len(windows)
                if (label, arm, home) == ("first12", "parked", "7"):
                    assert windows[25] == (14, 5, 12)
                    assert trial["books"]["12"] == "0301"
    assert counts == {8: 16, 4: 1, 5: 1, 6: 2}
    assert sum(k * v for k, v in counts.items()) == 149
    assert len(distinct) == 6 and sum(distinct.values()) == 37
    oblique_control()
    print(
        "20 probe histories, 149 nested windows. Six distinct routes, 37 windows. Equal-mass oblique control passes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
