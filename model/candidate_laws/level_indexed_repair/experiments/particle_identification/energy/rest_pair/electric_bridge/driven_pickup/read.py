"""Cold reconstruction of opposed paid drives, reciprocal singles and simultaneous probes."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRE = run_path(str(HERE.parent / "read.py"))
B, INNER, J, D, N, X, Y, Z = [
    PRE[k] for k in ("B", "INNER", "J", "D", "N", "X", "Y", "Z")
]
K, T = 32674328, 32674317
SMALL = (B, INNER, J, D, N)
LARGE = (*SMALL, X, Y, Z, 32674407, 32674429, 32674423, 32674321, 32674323)
PROG = {"A": (22, -19, -5, 2), "B": (27, -28, -4, 5)}
EXPECTED = {
    "A": (1, 8, -6, 1, 1, 22, -19, 0, 48, 10, -61, 3, 3),
    "B": (1, 10, -9, 2, 2, 27, -28, 0, 65, 6, -81, 4, 5),
}
load = PRE["load"]


def positions(data, chart):
    return {int(k): PRE["bid"](bid, chart)[2:] for k, bid in data.items()}


def clear(book, chart, initial, final, grants):
    """Prices determine the opening surplus. Every local credit and debit funds the next job."""
    sent = PRE["paid"](book, chart)
    start, end = positions(initial, chart), positions(final, chart)
    assert set(start) == set(end)
    for u, (price, door) in start.items():
        stock = 2 - price + grants.get(str(u), 0)
        for mark in bytes.fromhex(book.get(str(u), "")):
            if mark < 3:
                assert stock > 1 and mark == door
                stock -= 1
                door = (door + 1) % 3
            else:
                stock += 1
        assert (stock, door) == (1, end[u][1]) and end[u][0] == 1
    assert all(u in start for u, v in sent)
    return sent


def audit(lab, chart):
    return {
        mode: clear(r["book"], chart, lab["initial"], r["final"], r["grants"])
        for mode, r in lab["trials"].items()
    }


def delta(a, b):
    return {
        e: a.get(e, 0) - b.get(e, 0)
        for e in a.keys() | b.keys()
        if a.get(e, 0) != b.get(e, 0)
    }


def local_turns(a, b, chart, roster, n):
    out = {}
    for u in roster:
        turns = {F(a[u, v] - b[u, v], n) for v in chart[u][0]}
        assert len(turns) == 1
        out[u] = turns.pop()
    return out


def compare_receivers(inputs, small, chart, expected, programme):
    h = expected | dict.fromkeys(
        {v for u in SMALL for v in chart[u][0]} - set(SMALL), 0
    )
    h.update(dict(zip((X, Y, T, K), PROG[programme], strict=True)))
    assert all(3 * h[u] == sum(h[v] for v in chart[u][0]) for u in SMALL)
    cal = small["calibration"]["trials"]
    for s, sign in (("+", 1), ("-", -1)):
        g = {
            str(u): 141 * sign * value
            for u, value in zip((INNER, J, D, N), PROG[programme], strict=True)
            if sign * value > 0
        }
        assert cal[f"{programme}/{s}"]["grants"] == g
        for arm in ("blank", "caught", "local"):
            assert small[arm]["trials"][f"{programme}/{s}"]["grants"] == g
    for arm in ("blank", "caught", "local"):
        response = 0
        trial = small[arm]["trials"]["off"]
        for (_, v), count in inputs[arm]["off"].items():
            if v not in SMALL:
                response += h[v] * count
        start = positions(small[arm]["initial"], chart)
        end = positions(trial["final"], chart)
        for u, (_, k) in start.items():
            changes = [h[u] - h[v] for v in chart[u][0]]
            response += sum(changes[: end[u][1]]) - sum(changes[:k])
        assert response == int(arm != "blank") * h[B]
    assert sum(h[u] - h[v] for u, v in ((D, INNER), (INNER, B))) == h[D] - h[B]
    assert (h[D] - h[B]) / h[D] == (F(0) if programme == "A" else F(1, 2))


def panel(row, older, reverse):
    chart = {int(u): c for u, c in row["charts"].items()}
    sm = row["small"]
    for arm, (kind, label) in {
        "blank": ("flight", ""),
        "caught": ("flight", "B"),
        "local": ("local", "B"),
    }.items():
        assert sm[arm]["capture"] == older["tests"][kind][label]["capture"]
        assert positions(sm[arm]["initial"], chart)[B][0] == int(arm == "blank")
        assert sm[arm]["trials"]["off"]["grants"] == {}
    assert sm["local"]["trials"] == sm["caught"]["trials"]
    inputs = {arm: audit(lab, chart) for arm, lab in sm.items()}
    clear(
        sm["calibration"]["warm"],
        chart,
        sm["blank"]["initial"],
        sm["calibration"]["initial"],
        dict.fromkeys(map(str, SMALL), 3),
    )
    big = row["large"]
    clear(
        big["warm"],
        chart,
        big["first"],
        big["initial"],
        dict.fromkeys(map(str, LARGE), 3),
    )
    restored = {}
    for name, arm in big["arms"].items():
        restored[name] = clear(
            arm["book"], chart, big["initial"], arm["final"], arm["grants"]
        )
        assert sum(arm["grants"].values()) == 2600 - int(name == "short")
        assert all(str(u) not in arm["grants"] for u in (B, INNER, J, X, Y, Z))
        assert (arm["final"] == big["initial"]) == (name != "short")
    timetable = {}
    for programme in PROG:
        field = local_turns(
            inputs["calibration"][programme + "/+"],
            inputs["calibration"][programme + "/-"],
            chart,
            SMALL,
            141,
        )
        compare_receivers(inputs, sm, chart, field, programme)
        h = local_turns(restored[programme], restored["reference"], chart, LARGE, 1)
        assert [h[u] for u in LARGE] == list(EXPECTED[programme])
        assert {u: h[u] for u in SMALL} == field
        assert (h[B] / h[D], (h[X] + h[Y] + h[Z]) / h[N]) == (
            (F(1), F(3)) if programme == "A" else (F(1, 2), F(-1, 2))
        )
        for sign in "+-":
            k = f"{programme}/{sign}"
            for arm in ("caught", "local"):
                assert (
                    delta(inputs[arm][k], inputs["blank"][k])
                    == inputs[arm]["off"]
                    == {(B, N): 1, (N, K): 1}
                )
            assert sm["blank"]["trials"][k]["final"] == sm["blank"]["initial"]
            assert (
                sm["calibration"]["trials"][k]["final"] == sm["calibration"]["initial"]
            )
            dated = []
            for arm in ("blank", "caught"):
                w = bytes.fromhex(sm[arm]["trials"][k]["book"][str(N)])
                first = next(i for i, m in enumerate(w) if m < 3)
                assert (
                    all(chart[N][1][m - 3] == B for m in w[:first])
                    and chart[N][0][w[first]] == K
                )
                dated.append(first)
            timetable[k] = tuple(dated)
    assert timetable == (
        {"A/+": (0, 0), "A/-": (298, 1), "B/+": (0, 0), "B/-": (439, 1)}
        if reverse
        else {"A/+": (0, 1), "A/-": (324, 298), "B/+": (0, 1), "B/-": (460, 439)}
    )
    # Turn all acquired local compact slots into their ordered physical
    # counterparty and side before comparing collars.
    signs = {}

    def words(key, book):
        signs[key] = {
            u: tuple(
                (1, chart[int(u)][0][m]) if m < 3 else (-1, chart[int(u)][1][m - 3])
                for m in bytes.fromhex(w)
            )
            for u, w in book.items()
        }

    def survey(key, rows):
        signs[key] = {u: PRE["bid"](r, chart) for u, r in rows.items()}

    for arm, v in sm.items():
        for tag in ("warm", "capture"):
            if tag in v:
                words((arm, tag), v[tag])
        survey((arm, "initial"), v["initial"])
        for name, r in v["trials"].items():
            words((arm, name, "book"), r["book"])
            survey((arm, name, "final"), r["final"])
    for tag in ("first", "initial"):
        survey(("large", tag), big[tag])
    words(("large", "warm"), big["warm"])
    for name, r in big["arms"].items():
        words(("large", name), r["book"])
        survey(("large", name, "final"), r["final"])
    return signs


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    arcs = load(HERE / "books.json.gz")
    old = load(HERE.parents[1] / "reset.json.gz")
    for p in (0, 1):
        for s in (0, 1):
            narrow, wide = (arcs[f"{w}/{p}/{s}"] for w in (3, 5))
            assert panel(narrow, old[p], s) == panel(wide, old[p], s)
            assert (
                narrow["large"]["arms"]["A"]["book"]
                != wide["large"]["arms"]["A"]["book"]
            )
    assert 27 * 438 - 22 * 297 == 5292
    print("D,N each read 1 or 2. B reads one raw turn unit on both drives.")
    print("Perimeter funding alone gives X+Y+Z = +3 or -1/2 in those reference units.")
    print(
        "Caught and local add B→N→K in both directions. The mixed count on every contact is zero."
    )
    print("N's first-payment mixed dates give (27,22) and (297,438). Determinant 5292.")


if __name__ == "__main__":
    main()
