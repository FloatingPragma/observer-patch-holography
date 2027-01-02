"""A paid clock on the B flight. --native repeats the measured one-grant control."""

from collections import Counter, defaultdict
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "read.py"))
ROUTE = run_path(str(HERE.parent / "read.py"))
load, tickets = CLOCK["load"], CLOCK["tickets"]
N, K, B, REMOTE = (CLOCK[s] for s in ("N", "K", "B", "MOTOR"))
Z, F, G = (ROUTE[s] for s in ("Z", "F", "G"))
H, X, Y = 32674318, 32674404, 32674325
E, V = 32676882, 32674323

# Complete local payment words after release, hex as in the upstream books.
# Each pair gives the two intake priorities. Both widths and scans agree.
MOTOR = {
    32674307: "0400",
    32674315: "01",
    32674317: ("05020400", "03020400"),
    32674318: "0401",
    32674328: ("040103020500", "040105020300"),
    32674335: ("0502", "0302"),
    32676882: ("05", "03"),
}
BOTH = {
    32674307: "0400",
    32674315: ("0104020300", "0104020500"),
    32674317: ("05020400", "03020400"),
    32674318: "0401",
    32674323: "04",
    32674325: "0402",
    32674328: ("0301040205000301", "0501040203000501"),
    32674330: ("0301030205000401", "0501050203000401"),
    32674332: ("03010302", "05010502"),
    32674335: ("0205000401030205000401", "0203000401050203000401"),
    32674404: ("0500", "0300"),
    32676882: ("05", "03"),
}


def motor_words(raw, priority):
    return {str(u): v if isinstance(v, str) else v[priority] for u, v in raw.items()}


def certificate(chart, row):
    """Check the hypotheses of the backwards argument for arbitrary clock loads."""
    path = ROUTE["flight"](chart, row)
    assert path[-1] == E and str(E) not in row["residents"]
    counts = Counter(path[:-1])
    assert counts == {N: 5, K: 4, B: 2, G: 2, F: 1, Z: 1, REMOTE: 1, H: 1}
    excluded = {E}
    for u, v in reversed(list(zip(path, path[1:]))):
        assert v in excluded
        doors = chart[u][0]
        assert len(set(doors)) == 3 and None not in doors and v in doors
        stock, start = row["residents"][str(u)]
        assert stock == 1 + int(u == N)

        def outputs(n):
            return Counter(doors[(start + j) % 3] for j in range(n))

        # Each full clock turn adds one issue per neighbour on both sides.
        for r in range(3):
            additive = outputs(counts[u] + r) == outputs(counts[u]) + outputs(r)
            assert additive == (r == 0)
        assert outputs(3)[v] == 1
        excluded.add(u)
    assert excluded == set(path)


def replay(words, chart, row, signal):
    """Check each station's issues, receipts and final stock in the free runs."""
    stock = Counter({int(u): n for u, (n, _) in row["residents"].items()})
    stock[N] -= int(not signal)
    stock[REMOTE] += 1
    for key, raw in words.items():
        u = int(key)
        hand = row["residents"].get(key, [0, None])[1]
        for op in bytes.fromhex(raw):
            assert op < 6
            if op < 3:
                assert hand == op and stock[u] >= 2
                hand = (hand + 1) % 3
                stock[u] -= 1
            else:
                stock[u] += 1
    assert all(n in (0, 1) for n in stock.values())
    return CLOCK["counts"](words, chart)


def timing(words, chart, wait):
    """Exhibit two comparison charts for the same signed order. D = 2."""
    notes = defaultdict(list)
    for route in (
        (N, K, N, B, N, Z, N, K, N, B, REMOTE, X, REMOTE, B, Y, B, N, Z, V),
        (REMOTE, H, G, K, F, K, G, E),
    ):
        delay = 0
        for j, (u, v) in enumerate(zip(route, route[1:])):
            if u == X:
                delay += wait
            sent = 2 * j + delay
            notes[u].append((sent, chart[u][0].index(v)))
            notes[v].append((sent + 1, 3 + chart[v][1].index(u)))
    for events in notes.values():
        events.sort()
        assert len(set(t for t, _ in events)) == len(events)
    assert {
        str(u): bytes(op for _, op in events).hex() for u, events in notes.items()
    } == words
    ns = [t for t, op in notes[N] if op >= 3]
    assert ns == [3, 7, 11, 15, 31 + wait]


def check(chart, row, joint, motor):
    certificate(chart, row)
    bare = row["books"]
    a = CLOCK["counts"](bare, chart)
    c = replay(motor, chart, row, False)
    d = replay(joint, chart, row, True)
    assert (a.total(), c.total(), d.total()) == (17, 9, 25)
    assert not (a - d) and not (c - d)
    assert ((a + c) - d).total() == 9 and (d - (a + c)).total() == 8
    assert len((a + c) - d) + len(d - (a + c)) == 17
    assert joint[str(N)].startswith(bare[str(N)]) and len(bare[str(N)]) == 18
    assert joint[str(K)] != bare[str(K)]
    words = {int(u): bytes.fromhex(w) for u, w in joint.items()}
    out, inc = ROUTE["times"](words, chart, {})
    assert ROUTE["complete_calls"](N, K, out, inc) == [(0, 0), (1, 1)]
    assert [n for _, n in out[N, K]] == [0, 3]
    assert [n for _, n in inc[N, K]] == [1, 4]
    assert [n for _, n in inc[N, B]] == [2, 5]

    graph, pairs = tickets(joint, chart)
    chain = [pairs[K, N][1][1]]
    for u, v, i in (
        (N, B, 1),
        (B, REMOTE, 0),
        (REMOTE, X, 0),
        (X, REMOTE, 0),
        (REMOTE, B, 0),
        (B, Y, 0),
        (Y, B, 0),
        (B, N, 1),
    ):
        chain.extend(pairs[u, v][i])
    assert (chain[0], chain[-1]) == ((N, 8), (N, 10))
    assert all(q in graph[p] for p, q in zip(chain, chain[1:]))
    assert all(a[e] == c[e] == 0 for e in ((REMOTE, X), (X, REMOTE), (B, Y), (Y, B)))
    for wait in (0, 4):
        timing(joint, chart, wait)


def reacquire(key, native, opening, row, joint, motor):
    bank = native["prepare"](key, opening, row)
    for signal, ref in ((True, joint), (False, motor)):
        trial = native["OLD"]["copy"](bank)
        cut = native["current"](trial)
        if not signal:
            trial.park(N)
        trial.funds(REMOTE, 1)
        native["settle"](trial, int(key[-1]))
        assert trial.pages(cut) == ref
    assert native["trial"](bank, "bare", int(key[-1]))["books"] == row["books"]


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Enable assertions and use at most --native.")
    archive = load(HERE.parent / "books.json.gz")
    mesh = load(HERE.parents[1] / "books.json.gz")
    if sys.argv[1:]:
        native = run_path(str(HERE / "acquire.py"))
        upstream = load(HERE.parents[3] / "books.json.gz")
    assert set(archive) == {
        f"{w}/{p}/{r}" for w in (3, 5) for p in range(2) for r in range(2)
    }
    for key, data in archive.items():
        row = data["flight/both"]
        chart = {int(u): r for u, r in mesh[key]["chart"].items()}
        joint, motor = (motor_words(b, int(key[2])) for b in (BOTH, MOTOR))
        check(chart, row, joint, motor)
        if sys.argv[1:]:
            reacquire(key, native, upstream[key], row, joint, motor)
    print(
        "8 collar panels. 8 senders and one vacancy exclude any additive clock contact."
    )
    print("17 + 9 separately, 25 jointly. Two extra calls between N receipts 4 and 5.")


if __name__ == "__main__":
    main()
