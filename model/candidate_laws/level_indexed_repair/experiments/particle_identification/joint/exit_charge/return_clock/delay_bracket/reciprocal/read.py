"""Test two affine clocks against every causally ordered pair of their receipts."""

from copy import deepcopy
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OUTER = run_path(str(HERE.parent / "outer_read.py"))
load, Books = OUTER["load"], OUTER["Books"]


def affine(books, p, m):
    """Return a strict causal receipt dating (period at p=1), or None.

    Each ordered cross-station pair bounds the middle clock offset by i−r*j,
    where i and j are pilot and middle receipt ordinals. Eliminating the offset
    gives an open interval in the middle period r, solved using exact rationals.
    """
    dates = {
        u: [(data[3], (t, "in")) for t, data in books.events.items() if data[1] == u]
        for u in (p, m)
    }
    lower, upper = [], []
    for i, P in dates[p]:
        for j, M in dates[m]:
            if P in books.past[M]:
                lower.append((i, j))
            if M in books.past[P]:
                upper.append((i, j))
    lo, hi = Fraction(0), None
    for i, j in lower:
        for k, last_middle in upper:
            coeff = last_middle - j
            rhs = k - i
            if coeff > 0:
                bound = Fraction(rhs, coeff)
                hi = bound if hi is None else min(hi, bound)
            elif coeff < 0:
                lo = max(lo, Fraction(rhs, coeff))
            elif rhs <= 0:
                return None
    if hi is not None and lo >= hi:
        return None
    period = (lo + hi) / 2 if hi is not None else lo + 1
    floors = [i - period * j for i, j in lower]
    ceilings = [i - period * j for i, j in upper]
    if floors and ceilings:
        offset = (max(floors) + min(ceilings)) / 2
    elif floors:
        offset = max(floors) + 1
    elif ceilings:
        offset = min(ceilings) - 1
    else:
        offset = Fraction(0)
    assert all(x < offset for x in floors) and all(offset < x for x in ceilings)
    return period, offset


def check():
    data = load(HERE / "books.json.gz")
    previous = load(HERE.parent / "roundtrips.json.gz")
    base = load(HERE.parent.parent / "books.json.gz")
    assert set(data["rows"]) == {
        f"{i}/{r}/{n}" for i in (0, 3) for r in ("return", "divert") for n in (0, 1)
    }
    for key, run in sorted(data["rows"].items()):
        i, route, source = key.split("/")
        source, i = int(source), int(i)
        a, m, t = base["ring"][i : i + 3]
        p = base["rim"][i + 1]
        driver = data["roster"][str(p)][0][0]
        old = previous["rows"][key + "/1"]
        assert all(
            run[k] == old[k]
            for k in ("opening", "baseline", "admission", "cuts", "ack1")
        )
        assert all(
            v == previous["roster"][u]
            for u, v in data["roster"].items()
            if u in previous["roster"]
        )
        b = Books(data["roster"])
        d, x = [b.take(raw) for raw in run["opening"]]
        assert b.events[d][:2] == [driver, p] and b.events[x] == [p, m, 1, 1]
        science = [b.take(step["entries"]) for step in run["cuts"]]
        assert len(science) == 3 * source
        y = [b.take(raw) for grant, raw in run["ack1"]][-1]
        assert b.events[y][:2] == [m, p]
        assert b.events[y][3] - b.events[x][2] == 1
        inner_m = b.events[y][2] - b.events[x][3]
        assert inner_m == source * (1 + (route == "return"))
        if science:
            A, B, C = science
            assert b.events[A][:2] == [a, m] and b.events[B][:2] == [m, t]
            assert (
                (x, "in") in b.past[A, "in"]
                and (A, "in") in b.past[B, "out"]
                and (B, "out") in b.past[y, "out"]
            )
        assert set(run["cases"]) == {"1/1/1", "1/0/1", "3/3/1", "3/0/1", "3/3/0"}
        fits = []
        for name, arm in sorted(run["cases"].items()):
            n, early, gate = map(int, name.split("/"))
            assert arm["requested"] == (m if gate else driver)
            copy = deepcopy(b)

            def turns(block, count):
                assert len(block) == 3 * count
                for j in range(count):
                    tt = [copy.take(raw) for raw in block[3 * j : 3 * j + 3]]
                    assert all(copy.events[tkt][0] == driver for tkt in tt)
                    assert sorted(copy.events[tkt][1] for tkt in tt) == sorted(
                        data["roster"][str(driver)][0]
                    )

            turns(arm["before"], early)
            answers = [copy.take(raw) for raw in arm["answer"]]
            assert len(answers) == 3 * gate
            turns(arm["after"], n - early)
            if not gate:
                continue
            assert all(copy.events[k][0] == p for k in answers)
            z = answers[-1]
            assert copy.events[z][:2] == [p, m] and z[:2] == x[:2] and z[2] == 2
            seq = [(x, "out"), (x, "in"), (y, "out"), (y, "in"), (z, "out"), (z, "in")]
            assert all(s in copy.past[t] for s, t in zip(seq, seq[1:]))
            outer_m = copy.events[z][3] - copy.events[y][2]
            inner_p = copy.events[z][2] - copy.events[y][3]
            assert outer_m == 1 and inner_p == early
            witness = affine(copy, p, m)
            fits.append((early, n, inner_m, inner_p, witness))
            assert bool(witness) == (not inner_m or not inner_p)
        if i == 0:
            print(key, fits)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run_path(str(HERE.parent / "roundtrips.py"))["compare"]()
    check()
