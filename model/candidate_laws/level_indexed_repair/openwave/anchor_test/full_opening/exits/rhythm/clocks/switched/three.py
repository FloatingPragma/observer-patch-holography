"""Three direct payments force an interval inequality on two passive books."""

from collections import Counter
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().with_name("read.py")))
D = R["D"]


def positions(word, code):
    return [j for j, b in enumerate(word, 1) if b == code]


def test(slots, pages, u, v, numbers, end, repeats=None):
    """Use u to v, v to u, u to v. All positions are one-based after the grant."""
    words = {z: bytes.fromhex(pages[str(z)]) for z in (u, v)}
    cuts = {u: [], v: []}
    for (s, r), j in zip(((u, v), (v, u), (u, v)), numbers, strict=True):
        issued = positions(words[s], 248 + D[s].index(r))
        received = positions(words[r], 251 + slots[r].index(s))
        assert len(issued) == len(received)
        cuts[s].append(issued[j - 1])
        cuts[r].append(received[j - 1])
    gaps = {}
    for s, r in ((u, v), (v, u)):
        i, j, k = cuts[s]
        assert i < j < k
        word = words[s]
        if repeats:
            # Confirm the entire test is inside a pair of repeated local books.
            ticks = positions(word, 248 + D[s].index(r))
            a, b, c = [ticks[24 + t * repeats[s]] - 1 for t in range(3)]
            assert a < i < k <= b
            assert word[a:b] == word[b:c]
        shift = 0 if end else -1
        gaps[s] = [Counter(word[p + shift : q + shift]) for p, q in ((i, j), (j, k))]
    left, right = gaps[u]
    first, last = gaps[v]
    assert left <= right and first >= last
    assert left != right or first != last
    return cuts, right - left, first - last


def check():
    for flip, cold, panel in R["archive"]():
        slots, _, _ = R["X"]["initial"](1744, flip, cold)
        for x, pages in panel:
            assert not ({7, 20} & (R["RING"] | {x}))
            for ids, end in [((200, 175, 202), True), ((78, 69, 80), False)]:
                result = test(slots, pages, 7, 20, ids, end)
                if x == 15:
                    print("Priority", flip, "end" if end else "start", result)
            if x == 15:
                assert {31, 36} <= set(R["interior"](R["RING"] | {x}))
                for ids, end in [((56, 88, 70), True), ((68, 98, 72), False)]:
                    result = test(slots, pages, 36, 31, ids, end, {36: 126, 31: 176})
                    print("Priority", flip, "end" if end else "start", result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
