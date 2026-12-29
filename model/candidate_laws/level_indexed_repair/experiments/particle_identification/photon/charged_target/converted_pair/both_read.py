"""Read both native target dates, then compare with independently measured charges."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOC = run_path(str(HERE / "location_read.py"))
EXP = LOC["EXP"]
load, peers, ticket = (EXP[k] for k in ("load", "peers", "ticket"))
T, D, B, N, W, C, M, V, A, J, X, LEFT, RIGHT = (
    LOC[k]
    for k in ("T", "D", "B", "N", "W", "C", "M", "V", "A", "J", "X", "LEFT", "RIGHT")
)
U = RIGHT[0]
CASES = ("flight", "local", "divert", "quiet", "direct")
ORDERS = ("left", "right", "together", "leftFirst", "rightFirst")


def measure(panel):
    assert set(map(int, panel)) == {T, D, B, N, W}
    state = {}
    for key, (cost, word, receipt) in panel.items():
        u = int(key)
        mask, k = divmod(word, 8)
        assert cost in (1, 2) and mask == {W: 8, N: 16}.get(u, 0)
        assert receipt == ticket(u, peers(u)[k])[1] + 8 * mask
        state[u] = 2 - cost, k
    return state


def charges(row, turn, case, joint, target, q, offsets):
    primer, opening, raw, final = row
    assert primer == target["primers"]["guard"]
    start, end = measure(opening), measure(final)
    assert all(end[u][0] == 1 for u in end)
    assert peers(T)[end[T][1]] == A and peers(D)[end[D][1]] == U
    if case in ("flight", "local", "divert"):
        kind = "last" if case == "local" else "flight"
        old = joint["flights"][f"{turn}/{kind}"]
        if case == "divert":
            # Replace just the B-T-B return by immediate forwarding at B.
            at_b = EXP["BASE"]["decode_prefix"](old, 1940)
            assert at_b[-5:] == [B, T, B, D, N]
            assert raw == old[:-16] + old[-8:]
        else:
            assert raw == old
        path = EXP["BASE"]["decode_prefix"](raw, B if case == "local" else 1940)
        edges = list(zip(path, path[1:]))
        grants = [path[0]]
    else:
        assert (
            raw == joint["flights"][f"{turn}/{'both' if case == 'direct' else 'off'}"]
        )
        edges = [(T, B), (D, N)] if case == "direct" else []
        grants = [T, D] if case == "direct" else []

    state = start.copy()
    counts, balance = Counter(), Counter()
    for u in grants:
        balance[u] += q.get(u, 0)
        if u in state:
            n, h = state[u]
            state[u] = n + 1, h
    for u, v in edges:
        counts[v] += 1
        balance[u] -= q.get(v, 0)
        balance[v] += q.get(v, 0)
        if u in state:
            n, h = state[u]
            assert n == 2 and peers(u)[h] == v
            state[u] = 1, (h + 1) % 3
        if v in state:
            n, h = state[v]
            state[v] = n + 1, h
    assert state == end
    measured = {}
    for u, (n, h) in start.items():
        s, k = end[u]
        offset = offsets.get(u, (0, 0, 0))
        measured[u] = ((s - n) * q.get(u, 0) + offset[k] - offset[h]) % 3
    assert EXP["nonzero"](measured) == EXP["nonzero"](balance)
    if case == "divert":
        assert EXP["nonzero"](measured) == {B: 1, D: 2}
    elif case == "quiet":
        assert not EXP["nonzero"](measured)
    else:
        assert EXP["nonzero"](measured) == {T: 1, D: 2}
    return counts, measured


def report(row, guards, order, counts):
    """Check the local original-before-copy operation on each delivered contact."""
    tapes, pages = row
    mask = Counter({M: 1, V: 1, C: 3, W: 8, N: 16})
    mask[A] = 4 * (guards in ("A", "both"))
    mask[U] = 4 * (guards in ("U", "both"))
    ticks = counts.copy()
    for u in (C, V):
        ticks[u] += 1
    expected = defaultdict(bytearray)
    page = defaultdict(lambda: [None, None])
    page[C][0] = [C, 1]

    def pay(u, v):
        out, got = ticket(u, v)
        expected[u].append(out + 8 * mask[u])
        expected[v].append(got + 8 * mask[u])
        ticks[v] += 1
        joined = mask[u] | mask[v]
        for j, pair in enumerate((3, 24)):
            if joined == pair and joined != mask[v]:
                assert page[v][j] is None
                page[v][j] = [v, ticks[v]]
            if page[v][j] is None:
                page[v][j] = page[u][j]
        mask[v] = joined

    left = (C, T, *LEFT)
    right = (W, N, D, *RIGHT)
    paths = {
        "left": [left],
        "right": [right],
        "leftFirst": [left, right],
        "rightFirst": [right, left],
        "together": [left, right],
    }
    for path in paths[order]:
        for u, v in zip(path, path[1:]):
            pay(u, v)
    if len(paths[order]) == 2:
        pay(J, X)
    assert tapes == {str(u): t.hex() for u, t in expected.items()}
    assert pages == {str(u): page[u] for u in (C, N, T, D, A, U, J, X)}
    return pages[str(X)]


def main():
    data = load(HERE / "both.json.gz")
    joint = load(HERE / "joint.json.gz")
    target = load(HERE / "target.json.gz")
    charge = load(HERE.parents[2] / "charge/books.json.gz")
    q, offsets = EXP["BASE"]["BASE"]["CHARGE"]["calibrate"](charge)
    assert (q[T], q[D]) == (1, 2)
    assert all(q.get(v, 0) == 0 for u in (T, D) for v in peers(u))
    assert len(data["exposures"]) == 10 and len(data["reports"]) == 80
    for turn, case in product((1, -1), CASES):
        key = f"{turn}/{case}"
        counts, measured = charges(
            data["exposures"][key], turn, case, joint, target, q, offsets
        )
        for guards in ("A", "U", "both", "neither") if case == "flight" else ("both",):
            for order in ORDERS:
                row = data["reports"][f"{key}/{guards}/{order}"]
                dates = report(row, guards, order, counts)
                if order in ("left", "right"):
                    assert dates == [None, None] and str(X) not in row[0]
                    continue
                assert [d[0] == u for u, d in zip((T, D), dates, strict=True)] == [
                    guards in ("A", "both"),
                    guards in ("U", "both"),
                ]
                if guards == "both":
                    assert row[0][str(X)] == "fb"
                    for u, (_, date) in zip((T, D), dates, strict=True):
                        admitted = int(case == "direct")
                        assert q[u] * (date - 1 + admitted) % 3 == measured[u]
                    if order == "together":
                        print(turn, case, dates)
    print(
        "All 30 paired readings with both guards recover both charges with known admissions."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
