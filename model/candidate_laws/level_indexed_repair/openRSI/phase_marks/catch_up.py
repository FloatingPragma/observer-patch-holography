"""Receipt timing under two local clock rules on the 38 late choices."""

from collections import Counter, defaultdict
from graphlib import CycleError, TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RELAY = run_path(str(HERE / "relay_delay.py"))
T, IDS = RELAY["T"], RELAY["IDS"]
SHA = "015d61c2152ac278b51e9b632c46aefff0b5def893b2bace691973cdee08e5dc"
PATH = ((3, 107), (3, 108), (10, 174), (10, 175), (23, 122), (23, 123), (40, 41))
FLAG = {3, 10, 23, 40}


def records():
    ((key, marks, trials),) = T["load"](HERE / "delay_trials.json.gz", SHA)
    assert key == [True, 0, 0, 0, 113, 118]
    cut = dict(zip(IDS, marks, strict=True))
    assert cut[10] == 114 and len(trials) == 38
    first, final, data = [], [], []
    for n, (choice, raw, full) in enumerate(trials):
        assert n == choice
        assert all(b.startswith(a) for a, b in zip(raw, full, strict=True))
        data.append(dict(zip(IDS, (bytes.fromhex(s) for s in full), strict=True)))
        first.append(T["decode"](key, raw))
        final.append(T["decode"](key, full))
        for w, extra in ((first[n], 66 + n), (final[n], 103)):
            RELAY["tickets"](w)
            for u, seq in w.items():
                assert sum(1 if x < 0 else -1 for x in seq) == extra * (u == 10)
                assert seq[: cut[u]] == first[0][u][: cut[u]]
    for u in IDS:
        assert len({len(w[u]) for w in final}) == 1
    return cut, first, final, data


def ordinal(w, u, i):
    return sum(v > 0 for v in w[u][:i])


def check_swap(first):
    incoming = []
    for n in (35, 36):
        w = first[n]
        names, _ = RELAY["tickets"](w)
        i, j = (178, 125) if n == 35 else (179, 124)
        assert w[10][i - 1] == 23 and w[23][j - 1] == 10
        assert names[10, i] == names[23, 249 - j] == (23, 10, 21)
        assert names[23, j] == names[10, 357 - i] == (10, 23, 47)
        assert ordinal(w, 10, i) == 39 and ordinal(w, 23, j) == 63
        incoming.append(
            tuple(tuple(v for v in w[u][:a] if v > 0) for u, a in ((10, i), (23, j)))
        )
    assert incoming[0] == incoming[1]
    for u, last, expected in [(10, 177, (23, -23)), (23, 123, (-10, 10))]:
        a, b = first[35][u], first[36][u]
        assert a[:last] == b[:last]
        assert a[last : last + 2] == expected and b[last : last + 2] == expected[::-1]
    print(
        "Reversed arrival order, matched incoming prefixes through receipts 39 and 63"
    )


def check_chain(first, final, data):
    # Each edge on the path follows either local order or a matched ticket.
    for n in (30, 33):
        w = final[n]
        names, _ = RELAY["tickets"](w)
        assert names[3, 107] == names[10, 173] == (10, 3, 46)
        assert names[3, 108] == names[10, 174] == (3, 10, 18)
        assert names[10, 175] == names[23, 122] == (10, 23, 46)
        assert names[23, 123] == names[40, 41] == (23, 40, 21)
        assert w[3][106:108] == (10, -10)
        assert w[10][173:175] == (3, -23)
        assert w[23][121:123] == (10, -40)
        assert w[40][40] == 23
        assert all((i > len(first[n][u])) == (n == 30) for u, i in PATH)
        for u, i in PATH:
            assert w[u][:i] == final[33][u][:i]
            assert data[n][u][:i] == data[33][u][:i]
    for u in (3, 40):
        assert data[32][u] == data[33][u]
        assert final[32][u] == final[33][u]
    assert ordinal(final[32], 3, 107) == 54 and ordinal(final[32], 40, 41) == 21
    assert len(first[32][10]) == 172
    assert {u for u in IDS if final[32][u] != final[33][u]} == {10, 23}
    assert final[32][23][:121] == final[33][23][:121]
    assert final[32][23][120:122] == (38, -40)
    assert final[33][23][121] == 10 and final[32][40][41] == -42
    names, _ = RELAY["tickets"](final[32])
    assert names[3, 107] == names[10, 173] == (10, 3, 46)
    assert names[40, 41] == names[23, 122] == (23, 40, 21)
    for n, ends in [
        (30, (106, 170, 118, 40)),
        (32, (106, 172, 122, 42)),
        (33, (108, 177, 124, 42)),
    ]:
        assert tuple(len(first[n][u]) for u in (3, 10, 23, 40)) == ends
    print("Path through four sites before the gate at 33 and after it at 30")


def predecessors(w):
    issued = {}
    for u, seq in w.items():
        counts = Counter()
        for i, v in enumerate(seq, 1):
            if v < 0:
                counts[-v] += 1
                issued[u, -v, counts[-v]] = (u, i)
    for u, seq in w.items():
        counts = Counter()
        for i, v in enumerate(seq, 1):
            if i > 1:
                yield (u, i - 1), (u, i)
            if v > 0:
                counts[v] += 1
                yield issued[v, u, counts[v]], (u, i)


def witness(cut, first, final, flags, gate):
    # One date per site, signed prefix and current visible bit. No future input.
    g = defaultdict(set)
    for n, w in enumerate(final):
        key = {}
        for u, seq in w.items():
            end = len(first[n][u])
            for i in range(1, len(seq) + 1):
                key[u, i] = (u, seq[:i], u in flags and i > end)
            g["choice"].add(key[u, cut[u]])
            g[key[u, cut[u] + 1]].add("choice")
            if gate and end < len(seq):
                g[key[u, end + 1]].add(n)
            if gate:
                g[n].add(key[u, end])
        for a, b in predecessors(w):
            g[key[b]].add(key[a])
    ordered = tuple(TopologicalSorter(g).static_order())
    rank = {name: t for t, name in enumerate(ordered)}
    assert all(rank[x] < rank[y] for y, prev in g.items() for x in prev)
    print("With clearance" if gate else "Payment order only", len(rank), "dates")
    return rank


def check():
    cut, first, final, data = records()
    check_swap(first)
    check_chain(first, final, data)
    assert len(witness(cut, first, final, set(), False)) == 2611
    assert len(witness(cut, first, final, FLAG, True)) == 2782
    for site in FLAG:
        try:
            witness(cut, first, final, set(IDS) - {site}, True)
        except CycleError:
            continue
        raise AssertionError(f"Missing flag at {site} should force a cycle")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
