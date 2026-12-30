"""Reconstruct both sides of every payment and locate the measured sign difference."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
free = run_path(str(HERE.parents[2] / "read.py"))
p = free["lab"]
old = free["old"]
load = p["source"]["r"]["load"]
meter = old["meter"]
A, D, E, F = 32676866, 32676894, 32676876, 32670739
UPSTREAM = {32676866, 32676868, 32676871, 32676893}
sources = (A, D, F)
panel = dict.fromkeys(old["panel"], 2)


def survey(cut, words, reverse):
    old["replay"](cut, panel, words, reverse, 2)
    directions = meter["directions"](words)
    assert all(directions[u] == cut[1].get(u, 0) for u in panel)
    return directions


def measure(before, after, records, reverse):
    memory = {
        u: "".join(words.get(str(u), "") for words in records)
        for u in meter["listeners"]
    }
    return meter["read"](before, after, memory, reverse)


def changed_doors(left, right):
    return {u for u in left.keys() | right.keys() if left.get(u, 0) != right.get(u, 0)}


def source_run(start, before, row, donor, reverse):
    received = row["received"]
    cut, _, lost = old["replay"](start, {donor: 1}, received, reverse)
    assert not lost and cut[0] == start[0] | {F}
    if donor == F:
        assert received == {}
    else:
        route, _ = free["read_route"](start, donor, received, reverse)
        assert route[-2:] == (E, F) and len(route) - 1 == {A: 9, D: 5}[donor]
        assert len(bytes.fromhex(received[str(F)])) == 1
    after = survey(cut, row["caught_survey"], reverse)
    sign = {A: 1, D: -1, F: 0}[donor]
    assert measure(before, after, [received], reverse) == (sign % 3, sign)
    witnessed, _ = free["read_route"](cut, A, row["upstream"], reverse)

    bank = cut
    home = F
    flights = []
    for words in row["flights"]:
        assert home not in old["Q"]
        path, _ = free["read_route"](bank, home, words, reverse)
        bank, _, lost = old["replay"](bank, {home: 1}, words, reverse)
        assert not lost and path[-1] in bank[0]
        flights.append(path)
        home = path[-1]
    assert len(flights) == 12
    assert measure(
        before,
        survey(bank, row["final_survey"], reverse),
        [received, *row["flights"]],
        reverse,
    ) == (sign % 3, sign)
    return cut, after, witnessed, flights, bank


def check(mode, rows, initial):
    reverse = mode == "opposite"
    assert set(rows) == {"0", "1", "2"}
    assert F not in initial[0] and F not in old["Q"]
    for facing, cases in rows.items():
        h = int(facing)
        start = (initial[0], initial[1] | {F: h}, initial[2])
        before = survey(start, cases["survey"], reverse)
        assert set(cases) == {"survey", *(str(u) for u in sources)}
        outputs = [
            source_run(start, before, cases[str(u)], u, reverse) for u in sources
        ]
        plus, minus, direct = outputs
        assert plus[0][0] == minus[0][0] == direct[0][0] and plus[0][2] == minus[0][2]
        assert changed_doors(plus[0][1], minus[0][1]) == UPSTREAM
        assert changed_doors(plus[1], minus[1]) == UPSTREAM & panel.keys()
        distinct = [32670725, 32676871, 32676889]
        assert [result[2][1] for result in outputs] == distinct
        assert cases[str(A)]["received"][str(F)] == cases[str(D)]["received"][str(F)]
        x, y = (result[3] for result in (plus, minus))
        first = next(
            (j for j, (a, b) in enumerate(zip(x, y, strict=True)) if a != b), None
        )
        expected = [2, None, None] if mode != "local" else [2, 2, 1]
        assert first == expected[h]
        prefix = x[:first] if first is not None else x
        assert all(UPSTREAM.isdisjoint(path[:-1]) for path in prefix)
        assert all(path[1] == free["chart"](F)[h] for path in (x[0], y[0]))
        if first is not None:
            a, b = x[first], y[first]
            j = next(n for n, (u, v) in enumerate(zip(a, b)) if u != v)
            assert a[j - 1] == b[j - 1] in UPSTREAM
            assert UPSTREAM.isdisjoint(a[: j - 1])
            if h == 0:
                assert a[j - 1] == A and {a[-1], b[-1]} == {32670751, 32676891}
                assert len(a) == len(b) == 7
                assert (
                    x[:2]
                    == y[:2]
                    == direct[3][:2]
                    == [(F, 32670748), (32670748, 32670725)]
                )
                assert [result[3][2][0:2] for result in outputs] == [(32670725, A)] * 3
                assert [result[3][2][2] for result in outputs] == distinct
                assert [result[3][2][-1] for result in outputs] == [
                    32670751,
                    32676891,
                    32670742,
                ]
        else:
            assert cases[str(A)]["flights"] == cases[str(D)]["flights"]
            assert changed_doors(plus[4][1], minus[4][1]) == UPSTREAM
        if mode == "pulse":
            detail = (
                (x[first][j - 1], x[first][-1], y[first][-1])
                if first is not None
                else None
            )
            print(
                "Facing",
                h,
                "first differing flight",
                first + 1 if first is not None else None,
                detail,
                "last stops",
                x[-1][-1],
                y[-1][-1],
            )
        assert x[0] == y[0]
        assert (x[0] == direct[3][0]) == (h in (0, 1))


def main():
    data = load(HERE / "books.json.gz")
    reference = load(p["zero"].parents[1] / "books.json.gz")
    assert set(data) == set(reference) == {"pulse", "opposite", "local", "empty"}
    for mode, rows in data.items():
        initial = old["start"](mode, reference[mode]["launch"])
        if mode == "empty":
            assert not rows
            terminal = [
                free["read_route"](initial, u, reference[mode]["rows"][k][0], False)[0][
                    -2:
                ]
                for u, k in ((A, "positive"), (D, "negative"))
            ]
            assert terminal == [(A, old["X"]), (D, old["X"])]
            continue
        check(mode, rows, initial)
    print(
        "324 relaunches; three source signs measured again after capture and after 12 relaunches."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
