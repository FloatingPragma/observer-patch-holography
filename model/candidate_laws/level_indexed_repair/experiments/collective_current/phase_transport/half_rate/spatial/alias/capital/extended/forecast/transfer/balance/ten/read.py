"""Match both jobs on the same 52 prefixes and verify every paid contact."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
B = run_path(str(HERE.parent / "read.py"))
A = run_path(str(HERE / "acquire.py"))
L = run_path(str(HERE.parents[2] / "read.py"))
SHORT = run_path(str(A["SHORT"] / "read.py"))
Q = A["Q"]


def check():
    data = decompress(A["FILE"].read_bytes())
    assert (
        sha256(data).hexdigest()
        == "9a0566a9d4efc160b063cbdd28ec43f65cbeb40d64c1e9c80ea0e46e3eea9ebf"
    )
    prior = decompress(SHORT["FILE"].read_bytes())
    assert (
        sha256(prior).hexdigest()
        == "9fd5176dbb0bd3863571e6cd7a2c9786d95407090307391dce1ba027debff7ad"
    )
    keys, old = json.loads(prior)
    known = {
        (s, t, k): (lengths, jobs[0])
        for s, t, _, marks in old
        for k, (lengths, jobs) in enumerate(marks[:2], 1)
    }
    archive = Q["load"]()
    layouts = {n: Q["LAB"]["layout"](n) for n in (202, 5)}
    table = {}
    for row, tested in zip(A["A"]["openings"](), json.loads(data), strict=True):
        n, s, t, start, marks = row
        assert tested[:3] == row[:3]
        _, readers, rings, chart, _ = layouts[n]
        if n == 202:
            assert keys == sorted(chart) and A["order"](rings) == SHORT["ORDERS"][0]
        books, _ = Q["validate_release"](chart, rings, t, archive[f"{n}/{s}"][t])
        initial = dict(zip(sorted(chart), start, strict=True))
        roles = L["A"]["LAB"]["appointments"](readers, rings)
        order = A["order"](rings)
        prices = []
        for k, ((lengths, offers), buy) in enumerate(
            zip(marks[:2], tested[3], strict=True), 1
        ):
            if n == 202 and set(t) <= set("fo"):
                assert known.pop((s, t, k)) == (lengths, buy)
            words = L["CTRL"]["check_prefix"](chart, books, lengths, readers[1], k)
            long = total = 0
            primary = []
            supplies = []
            for reader, arm, (full, _) in zip(readers[:2], roles, offers, strict=True):
                x = L["PAID"]["companion"](chart, words, books, reader, k)
                y = B["at_cut"](words[arm[1]], initial[arm[1]])[0] - 1
                assert x in (0, 1) and y in (0, 1)
                primary.append(x)
                supplies.append(y)
                local = L["PAID"]["recover"](chart, words, initial, arm, x, y)
                cost = sum(L["PAID"]["review"](chart, words, arm, local, 20, full))
                assert cost == 17 - x * y
                long += cost
                total += x
            state = {v: B["at_cut"](words[v], initial[v]) for v in order}
            u, v, a, b = state
            for j, (p, q) in enumerate(((u, a), (v, b))):
                amount, d = state[p]
                assert amount == 0 and state[q][0] == 3 - primary[j]
                assert sum(chart[p][0][(d + r) % 3] == q for r in (0, 1)) == supplies[j]
                assert set(chart[p][0]) & set(state) == {q}
                assert set(chart[q][0]) & set(state) == {p}
            short = SHORT["bill"](chart, words, state, order, buy)
            assert short == 4 + sum(x * (1 - y) for x, y in zip(primary, supplies))
            assert short == long - 30 + total
            prices.append((long, short, total))
        assert table.setdefault(t, prices) == prices
    assert not known and len(table) == 64
    counts = Counter()
    for t, prices in table.items():
        T, W, N = map(sum, zip(*prices))
        assert W == T - 60 + N
        if set(t) <= set("fo"):
            h = (t[0] != t[1]) + (t[1] != t[2])
            assert (T, W, N) == (66 + h, 8 + h, 2)
        counts[T, W] += 1
    assert sum(q for (t, w), q in counts.items() if w != t - 58) == 40
    assert table["---"] == [(34, 6, 2)] * 2 and table["bbb"] == [(34, 4, 0)] * 2
    assert {w for t, w in counts if t == 68} == set(range(8, 13))
    for key in ("---", "f--", "o--", "b--", "bbb", "bb-", "--b"):
        assert sum(item[0] for item in table[key]) == (66 if key == "--b" else 68)
    print("Settings by long and short bill", sorted(counts.items()))
    return table


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
