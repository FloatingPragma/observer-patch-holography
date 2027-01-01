"""Check one detector on native receipts using a mean from the deferred command."""

from collections import Counter
from itertools import groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "witness.py"))
L = W["L"]
DIGEST = "96132646e78de1804a25c5cbe1c6f5a136defbf8bf170320239ca9a71cf850db"
WINDOWS = (13, 45, 77)
COMMANDS = ("00", "10", "01", "11")


def read_w(word, marks, slot):
    """Clock index n is the nth receipt from V. No F, U, or grant lookup."""
    doors = (op - 3 for op in word if op >= 3)
    r = [0] + [z for d, z in zip(doors, marks, strict=True) if d == slot]
    return r, {t: r[t + 2] - r[t + 1] for t in range(1, len(r) - 2)}


def payee(word, marks=None):
    blocks = word.split(bytes(range(3)))
    assert not blocks[0] and len(blocks) > 105
    credits = 0
    counts = [0]
    local = [None]
    for b in blocks[1:105]:
        assert all(3 <= op <= 5 for op in b)
        new = credits + len(b)
        local.append((b, tuple(marks[credits:new]) if marks is not None else ()))
        counts.append(new)
        credits = new
    return local, counts


def cleared(words, chart, f, y):
    """Check the leaf count used by a single payee. Y starts with one resident."""
    side = chart[f][0].index(y)
    d = chart[y][0].index(f)
    assert (side, d) == ((0, 2) if f == 663005 else (1, 0))
    assert sorted(chart[y][0]) == [-1, -1, f]
    groups = [tuple(g) for _, g in groupby(words[f], lambda op: op < 3)]
    total = 0
    touched = False
    for j in range(1, 105):
        intake, issued = groups[2 * j - 2 : 2 * j]
        back = touched and (total - 1) % 3 == d
        assert len(intake) == 2 + back
        if any(start - 2 <= j <= start + 16 for start in WINDOWS):
            assert len(issued) == len(intake)
        touched = side in issued
        total += touched


def read(lab, chart, run, two=False):
    p, _, d, _, _, f, y = sites = lab["sites"]
    u, w = lab["u"], lab["w"]
    leaf = chart[f][0].index(y)
    assert chart[f][0][(leaf + 2) % 3] == u
    v = chart[f][0][(leaf + 1) % 3]
    assert [
        (a, b)
        for a in chart[u][0]
        if a >= 0
        for b in chart[a][0]
        if b >= 0 and w in chart[b][0]
    ] == [(f, v)]
    words = {int(k): bytes.fromhex(x) for k, x in run["words"].items()}
    if two:
        cleared(words, chart, f, y)
    assert W["delivered"](words, chart, (u, w)) == run["marks"]
    root, delta = read_w(words[w], run["marks"][1], chart[w][1].index(v))
    a, c = payee(words[u], run["marks"][0])
    b, _ = payee(words[v])
    pairs = tuple(L["payments"](words[f], leaf))[:104]
    other = L["SRC"]["ORBIT"]["payees"](run["words"], chart, sites)
    assert pairs == tuple((x, y) if u == p else (y, x) for x, y in other)
    U, V = [(None,) + bits for bits in zip(*pairs, strict=True)]
    h = [None] + [len(a[t][0]) - int(U[t]) for t in range(1, 105)]
    return dict(a=a, b=b, u=U, v=V, h=h, credit=c, r=root, d=delta, word=words[w])


def lag(f, q, window, cmd):
    """U missing on j predicts V missing on j+lag."""
    return 1 + int(
        (f == 663005) ^ (q % 2 == 1) ^ (sum(map(int, cmd[:window])) % 2 == 1)
    )


def forecast(total, phase):
    """From four deferred-command advances only. No fit to the active responses."""
    a, b = divmod(total - 3, 3)
    assert 0 <= a <= 2
    if phase == 1:
        return sorted([0, a + 1, a + 1, a + b + 1])
    return sorted([0, a, a + 1, a + b + 2])


def click(total, advance):
    a, b = divmod(total - 3, 3)
    return int(a < advance < a + b + 2)


def trial(r, start, phase):
    # Check the causal premises before scoring W's data.
    stop = start + 16
    U, V = r["u"], r["v"]
    assert sum(U[start : start + 4]) == 3
    # Only U[t-2:t+1] and V[t-1:t+2] enter each jump.
    for t in range(start - 2, stop - 4):
        assert U[t] == U[t + 4]
    assert V[start - 1] or V[start]
    for n in range(start, stop + 1):
        assert V[n] == U[n - phase]
    for t in range(start - 1, stop):
        assert r["r"][t + 2] == r["credit"][t - 1 + V[t + 1]]


def exposure(bits, t):
    """Sum F receipt counts through each of four local issue groups."""
    return sum(sum(bits[1 : k + 1]) for k in range(t, t + 4))


def absolute(u, v, t, f, offset=0):
    """Two separate local predictions and a cross-check that cancels leaf funding."""
    e = int(f == 1727667)
    a, b = exposure(u, t), exposure(v, t)
    separation = b - a + 4 * e
    assert separation in (1, 2)
    assert (a + offset + e) % 3 == separation
    assert (2 * (b + offset - e)) % 3 == separation
    return separation


def earlier():
    cases = Counter()
    # Source archive has a different pulse time and sometimes two units at Y.
    for f, key, pairs, _ in L["source_words"]():
        u, v = [(False,) + x for x in zip(*pairs, strict=True)]
        offset = 2 if key[2:] == "leaf" else 0
        for t in range(37, 56):
            shift = absolute(u, v, t, f, offset)
            assert u[t : t + 4] == v[t + shift : t + shift + 4]
            assert ((exposure(u, t) + (f == 1727667)) % 3 == shift) == (offset == 0)
        cases[offset] += 1
    assert cases == {0: 256, 2: 32}
    print("Earlier books by extra units at Y", dict(cases))


def check():
    labs = W["load"]("outside/books", DIGEST)
    phases = Counter()
    shifts = Counter()
    edge = Counter()
    for lab in labs:
        chart = {int(k): v for k, v in lab["chart"].items()}
        runs = lab["runs"]
        f = lab["sites"][5]
        w = lab["w"]
        assert set(runs) == {"0", "1", "2"} | {
            str(q) + s for q, s in product(range(8), COMMANDS)
        }
        print("W", w, flush=True)
        adj = [read(lab, chart, runs[str(k)]) for k in range(3)]
        n = 68 if f == 663005 else 70
        assert [r["d"][n - 2] for r in adj] == ([2, 1, 0] if n == 68 else [3, 2, 0])
        data = {
            (q, s): read(lab, chart, runs[str(q) + s], two=True)
            for q, s in product(range(8), COMMANDS)
        }
        for q in range(8):
            assert len({data[q, s]["word"] for s in COMMANDS}) == 1
        for parity in (0, 1):
            qs = range(parity, 8, 2)
            for idx, start in enumerate(WINDOWS):
                rows = {cmd: [data[q, cmd] for q in qs] for cmd in COMMANDS}
                obs = range(start, start + 16)
                totals = {
                    t: sum(data[q, "00"]["d"][t] for q in (0, 2, 4, 6)) for t in obs
                }
                for cmd, group in rows.items():
                    shift = lag(f, parity, idx, cmd)
                    for r in group:
                        trial(r, start, shift)
                        if r["v"][start - 1] != r["u"][start - 1 - shift]:
                            edge[w, start - 1] += 1
                        if r["u"][start + 16] != r["u"][start + 20]:
                            edge[w, start + 16] += 1
                        for t in range(start, start + 13):
                            assert absolute(r["u"], r["v"], t, f) == shift
                    for k in ("a", "b"):

                        def marginal(setting):
                            return Counter(
                                tuple(r[k][t] for t in obs) for r in rows[setting]
                            )

                        assert marginal(cmd) == marginal("00")
                        if idx == 1 and cmd == "10":

                            def anchored(setting):
                                return {
                                    (
                                        sum(len(z[0]) for z in r[k][1:start]),
                                        tuple(r[k][t] for t in obs),
                                    )
                                    for r in rows[setting]
                                }

                            assert anchored(cmd).isdisjoint(anchored("00"))
                    assert len({tuple(r["u"][start : start + 4]) for r in group}) == 4
                    phases[w, shift] += 1
                    tests = []
                    for t in obs:
                        advances = sorted(r["d"][t] for r in group)
                        assert advances == forecast(totals[t], shift), (
                            f,
                            idx,
                            parity,
                            cmd,
                            t,
                            advances,
                            totals[t],
                            shift,
                        )
                        a, b = divmod(totals[t] - 3, 3)
                        assert all((r["h"][t], r["h"][t - 1]) == (a, b) for r in group)
                        assert sum(click(totals[t], v) for v in advances) == (
                            3 if shift == 1 else 1
                        )
                        if t == 45 and parity == 0 and cmd in ("00", "10"):
                            print(cmd, t, advances, totals[t])
                        shifts[w, a, b] += 1
                    for r in group:
                        out = [click(totals[t], r["d"][t]) for t in obs]
                        assert all(
                            sum(out[m : m + 4]) == (3 if shift == 1 else 1)
                            for m in range(13)
                        )
                        tests.append(sum(out))
                    assert set(tests) == ({12} if shift == 1 else {4})
        print("pass", w, flush=True)
    assert edge == {
        (1728335, 12): 4,
        (663001, 29): 4,
        (1728335, 29): 4,
        (663001, 61): 4,
        (1728335, 61): 4,
    }
    assert phases.total() == 48 and shifts.total() == 768
    print("Tested cohort windows, dates", phases.total(), shifts.total())
    print("Outside the needed phase range", dict(edge))
    earlier()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
