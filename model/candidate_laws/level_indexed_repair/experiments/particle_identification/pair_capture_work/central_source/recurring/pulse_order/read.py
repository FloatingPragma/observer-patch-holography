"""Read local causal paths, paid sources and funding ambiguities without the simulator."""

from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


CHART = {
    int(u): p for u, p in load(HERE.parent.parent / "books.json.gz")["chart"].items()
}
E, C, S, T, Y, A, B = 390, 389, 387, 408, 385, 412, 138


def read(halves):
    # The two counters identify the same directed ordinal at its endpoints.
    ins, outs = defaultdict(list), defaultdict(list)
    books = defaultdict(list)
    for half in halves:
        for home, word in half.items():
            u = int(home)
            senders, receivers = CHART[u]
            for raw in bytes.fromhex(word):
                slot, info = raw % 8, raw // 8
                assert slot < 6
                if slot < 3:
                    v = senders[slot]
                    outs[u, v].append((len(books[u]), info))
                    books[u].append(("out", v, info))
                else:
                    v = receivers[slot - 3]
                    ins[v, u].append((len(books[u]), info))
                    books[u].append(("in", v, info))
    assert ins.keys() == outs.keys()
    paired = {}
    for (u, v), hist in outs.items():
        for (i, m), (j, n) in zip(hist, ins[u, v], strict=True):
            assert m == n
            paired[u, i] = (v, j)
    return books, paired


def directions(book):
    return [v if k == "out" else -v for k, v, _ in book]


def sightings(events, word):
    # Require consecutive local events, with exact addresses.
    assert directions(events) == word


def check(row, q, turn, withdrawal="", second=False, sub=False):
    assert row["roles"] == [E, C, S, T, Y, A, B]
    books, pairs = read(row["halves"])

    def counted(u):
        return [peer for side, peer, _ in books[u] if side == "out"]

    if row["answer"] is not None:
        assert row["answer"][1:3] == [1, 0]
        assay = row["source_bid"]
        assay_books, _ = read([assay["books"]])
        assert assay["funded"][0] == C and assay["funded"][2] == q
        assert assay["refused"] - assay["funded"][1] == q
        exits = [E, A, B] if turn == 0 else [A, B, E]
        assert directions(assay_books[C]) == exits[:q]
    if withdrawal == "source":
        assert books[E][0][:2] == ("out", S)
        assert all(peer != C for peer in counted(E)[:1])
        assert [(v, k) for v, k in enumerate(directions(books[E]))][:3] == [
            (0, S),
            (1, -S),
            (2, C),
        ]
        return
    if withdrawal == "probe":
        assert counted(E)[0] == C and S not in counted(E)[:1]
        assert not any(m & 1 for _, _, m in books[C][:1])
        return
    assert row["answer"] == [1, 1, 0, 1]
    shots = ([E, A, B] if not turn else [A, B, E])[:q]
    # The branch that reached S has exactly one spendable unit until returning.
    expect = [-E, T, -T, E]
    assert directions(books[S])[:4] == expect and directions(books[T]) == [-S, S]
    assert pairs[E, 0] == (S, 0) and pairs[E, 1] == (C, 0)
    assert pairs[S, 1] == (T, 0) and pairs[T, 1] == (S, 2)
    count_r = shots.count(E)
    if not sub:
        assert counted(C)[:q] == shots
    else:
        count_r = 1
        assert counted(C) == []
    if second and q:
        assert directions(books[A])[:2] == [-C, C]
        assert directions(books[C])[:6] == [-E, *shots, -A, shots[0]]
        # The second credit explicitly enables a second source emission.
        assert pairs[A, 1] == (C, 4)
    extra = int(second and q > 0 and shots[0] == E)
    if not q or not count_r:
        sightings(books[E], [S, C, -S, Y])
        assert pairs[S, 3] == (E, 2) and pairs[E, 3][0] == Y
        return
    if sub:
        sightings(books[E], [S, C, Y, -S, S])
        assert pairs[S, 3] == (E, 3)
        return
    heard = directions(books[E])
    assert heard[:4] == [S, C, -C, Y]
    ix = shots.index(E) + 1
    assert pairs[C, ix] == (E, 2)
    # On the retained part of E's book, E launches the probe, arms C,
    # hears the source and pays Y before it gets the probe back.
    assert pairs[E, 3][0] == Y and pairs[S, 3][0] == E
    if extra:
        assert sorted(heard[4:6]) == sorted([-S, -C]) and heard[6:] == [S, C]
        assert books[E][6][2] == books[E][7][2] == 3
        assert pairs[C, 5][0] == E
    else:
        sightings(books[E], [S, C, -C, Y, -S, S])
        assert pairs[S, 3] == (E, 4) and pairs[E, 5][0] == S
        assert books[E][4][2] == 1 and books[E][5][2] == 3


def main():
    assert E in CHART[C][0] and {S, Y} <= set(CHART[E][0])
    assert not {S, Y} & set(CHART[C][0])
    for late, name in [(False, "books.json.gz"), (True, "second.json.gz")]:
        data = load(HERE / name)
        for key, row in data.items():
            if key == "substitute":
                check(row, 1, 0, sub=True)
                continue
            q, turn, w = key.split("/")
            check(row, int(q), int(turn), "" if w == "both" else w, late)
    print(
        "Held source of three: 387 on both orientations. Equal dose one: 387 versus 385."
    )
    print(
        "Returning source: C receives twice, then issues again. One arm pools both intakes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
