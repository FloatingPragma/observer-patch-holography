"""Infer the clock reading from bilateral reports and compare it to the independently delayed path."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
previous = run_path(str(HERE.parent / "comparator/read.py"))
d = previous["setup"]
load = previous["OLD"]["load"]
BASE, SPURS, CLOSING = d["find"]()
S, C, M, G = 1940, 160, 1936, 1943
REF, OPT, LONG = 1601, 417, 167
targets = {
    key: d["expand"](flight, sides, mask)
    for key, flight, sides, mask in d["experiments"]()
    if not key.startswith("g") or key in ("g0", "g1", "g3", "g7", "g15")
}


def unpack(raw, reverse):
    logs = {
        int(u): previous["words"](int(u), w, reverse and int(u) == C)
        for u, w in raw.items()
    }
    paid = Counter(
        (u, v) for u, entries in logs.items() for typ, v in entries if typ == "out"
    )
    heard = Counter(
        (v, u) for u, entries in logs.items() for typ, v in entries if typ == "in"
    )
    assert paid == heard
    return logs


def path(logs, route, skip=()):
    needed = defaultdict(list)
    for u, v in zip(route, route[1:]):
        needed[u].append(("out", v))
        needed[v].append(("in", u))
    for u in set(route[1:-1]) - set(skip):
        assert logs[u][: len(needed[u])] == needed[u], (u, logs[u], needed[u])


def order(raw, rev):
    return previous["receive"](raw[str(C)], rev)


def physical(raw, clocked):
    words = {}
    for k, entry in raw.items():
        if clocked:
            name, threshold, funding, blocked, reverse = k.split("/")
            threshold = int(threshold)
            funding = int(funding)
            block = bool(int(blocked))
            due = funding >= threshold
            extra_wait = threshold - 1
            route = BASE
            turns = ()
        else:
            name, stops, late, reverse, funding = k.split("/")
            funding = int(funding)
            extra_wait = int(late)
            block = False
            due = funding > 0
            turns = ((1622, 1617), (1619, 1996), (1605, 1986))
            route = d["expand"](BASE, turns, (1 << int(stops)) - 1)
        rev = bool(int(reverse))
        logs = unpack(entry, rev)
        assert logs[S][:3] == [("out", 1947), ("out", 2035), ("out", 1943)]
        assert not any(x in CLOSING or x in targets[name] for x in (1577, 2033))
        if clocked:
            assert logs[M] == [
                ("out", u) for _ in range(funding) for u in d["peers"](M)
            ]
            assert all(all(t == "in" for t, v in logs[u]) for u in (1577, 2033))
        if not clocked and funding == 2:
            payments = [v for op, v in logs[M] if op == "out"]
            assert payments[:6] == [G, 2033, 1577] * 2
        if not clocked and funding == 3:
            # Overfunding creates later releases. Treat only the prefix through the first.
            assert sum(w == ("out", BASE[2]) for w in logs[G]) == 2
        if not block:
            path(logs, targets[name])
        else:
            assert logs[targets[name][1]] == [("in", S)]
        path(logs, CLOSING)
        if due:
            i = logs[G].index(("out", BASE[2]))
            prefix = logs[G][:i]
            assert (
                prefix.count(("in", M)) == extra_wait + 1
                and prefix.count(("in", S)) == 1
            )
            if not clocked and funding == 3 and extra_wait:
                assert logs[1582][:2] == [("in", 1577), ("in", 1581)]
            else:
                path(logs, route, (G,))
        else:
            assert ("out", BASE[2]) not in logs[G]
        if clocked and not due:
            catcher = logs[C]
            assert (
                catcher.index(("in", LONG))
                < catcher.index(("out", REF))
                < catcher.index(("in", REF))
            )
        word = order(entry, rev)
        assert word.count("R") == int(due) and word.count("O") == int(not block)
        if (clocked and not block and funding == 6) or (not clocked and funding == 2):
            measured_wait = prefix.count(("in", M)) - 1
            measured_turns = sum(
                next(v for side, v in logs[u] if side == "out") == neighbour
                for u, neighbour in turns
            )
            words[name, measured_turns, measured_wait, rev] = word
    return words


def main():
    pilot = load(HERE / "books.json.gz")
    assert len(pilot) == 192
    bad = unpack(pilot["g0/2/0/0/2"], False)
    assert bad[1582][0] == ("in", 1577)
    assert bad[1943].count(("in", 1936)) == 3
    guard = load(HERE / "guard.json.gz")
    assert len(guard) == 156
    for k, entry in guard.items():
        _, _, late, rev, dose = k.split("/")
        if dose == "2":
            logs = unpack(entry, bool(int(rev)))
            assert logs[1582][0] == ("in", 1577 if int(late) else 1581)
    native = load(HERE / "aligned.json.gz")
    mounted = load(HERE / "clock.json.gz")
    assert len(native) == 156 and len(mounted) == 144
    two = physical(native, False)
    six = physical(mounted, True)
    passive = load(HERE.parent / "comparator/books.json.gz")
    for name, route in targets.items():
        marks = []
        for n in range(6):
            code = tuple(six[name, 0, n, rev] for rev in (False, True))
            if code == ("OR", "RO"):
                marks.append(n)
            else:
                assert code in (("RO", "RO"), ("OR", "OR"))
            for side in (0, 1):
                if 0 <= n - side < 4:
                    assert code == tuple(
                        two[name, n - side, side, rev] for rev in (False, True)
                    )
            for mask in range(32):
                if mask.bit_count() == n:
                    for rev in (False, True):
                        # The separately collected passive reference at each placement must predict the motor reading.
                        key = d["key"](name, mask, "open", rev)
                        assert order(passive[key], rev) == code[int(rev)]
        assert marks == [(len(route) - 17) // 2]
        for n in range(6):
            pair = tuple(six[name, 0, n, rev] for rev in (False, True))
            assert previous["read_pair"](*pair) == (marks[0] > n) - (marks[0] < n)
        for rev in (False, True):
            key = f"{name}/{marks[0] + 1}/6/0/{int(rev)}"
            catcher = previous["words"](C, mounted[key][str(C)], rev)
            assert {tuple(w) for w in catcher[:2]} == {("in", OPT), ("in", REF)}
        print(name, marks[0], "periods after first motor marker")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
