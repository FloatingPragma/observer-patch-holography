"""Compare the two bits with the records and count all controls, including misses."""

from collections import Counter, defaultdict, deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "trials.py"))


def audit(w, r, pair):
    # Replay the two post-cut credit streams in matched issue order. The
    # maximal old credit is irrelevant once a post-cut credit has arrived.
    ready = deque(w)
    mail = defaultdict(deque)
    start = {u: r["start"][str(u)][0] for u in w}
    pos = {u: (0, 0, 0, 0, 0, start[u]) for u in w}
    close = {}
    while ready:
        u = ready.popleft()
        i, a, b, d, run, n = pos[u]
        book = w[u]
        while i < len(book):
            inc, v = book[i]
            if inc:
                inbox = mail[v, u]
                if not inbox:
                    break
                x, y, sent = inbox.popleft()
                a, b = max(a, x), max(b, y)
                n += 1
                if u == 131:
                    a = n
                    assert max(4, pair["131"][n - 24]) == max(4, b)
                if u == 264:
                    b = n
                    assert max(23, pair["264"][n - 5]) == max(23, a)
                assert sent + 1 >= d + (run > 0)
                d, run = sent + 1, 0
                if (i + 1 == len(book) or not book[i + 1][0]) and r["start"][str(u)][
                    2
                ] == 1:
                    close[u, n] = d
            else:
                if run and run % 3 == 0:
                    d += 2
                run += 1
                if v != r["sink"]:
                    inbox = mail[u, v]
                    if not inbox:
                        ready.append(v)
                    inbox.append((a, b, d))
            i += 1
        pos[u] = i, a, b, d, run, n
    assert all(pos[u][0] == len(book) for u, book in w.items())
    assert not any(mail.values())
    assert all(pos[u][-1] - start[u] == len(pair[str(u)]) for u in (131, 264))
    return close


def old_stop(pair, k):
    return 1 + (pair["264"][11] >= 57) + (pair["131"][k - 24] >= 16)


def result(key, w, r, pair):
    edges, k, x, y = D["inspect"](w, r, pair)
    choice, z = D["arrival"](w, r, 264, 215, 14)
    assert k in (58, 59) and z in (15, 16)
    date = audit(w, r, pair)
    assert all(date[b] == date[a] + 1 for a, b in edges)
    assert date[131, 29] - date[131, 28] == date[170, 20] - date[170, 19] == 2
    assert date[131, 28] - date[131, 24] == 8
    t = date[131, k] - date[131, 57]
    assert t == 2 * (1 + x + y), key
    assert pair["131"][57 - 24] < z
    assert pair["264"][z - 5] < k
    # Is there a later causal opportunity to compare the two receipts?
    assert pair["131"][62 - 24] >= z and pair["264"][18 - 5] >= k
    return (k, z, x, y, t // 2), choice, edges


def main():
    by_key = {}
    for size in (5, 2, 3, 4):
        counts = Counter()
        first = Counter()
        shifted = Counter()
        misses = []
        contact = Counter()
        stream = (
            zip(D["trials"](5), D["trials"](5, True), strict=True)
            if size == 5
            else ((trial, None) for trial in D["trials"](size))
        )
        for (key, w, r, pair), other in stream:
            data, choice, edges = result(key, w, r, pair)
            k, z, x, y, t = data
            counts[int(x), int(y)] += 1
            contact[k, z] += 1
            if old_stop(pair, k) != t:
                misses.append(key)
            first[(pair["264"][10] >= 57) == (t == 3)] += 1
            if size == 2:
                by_key[key] = data
            if other is not None:
                assert key == other[0]
                after, arrival, other_edges = result(*other)
                assert after == data and edges == other_edges
                shifted[choice != arrival] += 1
        print(
            size, counts, contact, first, shifted, len(misses), misses[:7], flush=True
        )
        assert sum(counts.values()) == {2: 198, 3: 660, 4: 1485, 5: 321}[size]
        if size < 4:
            assert not misses
        if size == 4:
            assert set(misses) == {
                a + "/" + s
                for a in "AC"
                for s in ("0-12-27-44", "12-25-27-44", "27-44-46-71")
            }
        if size == 5:
            assert shifted == {True: 222, False: 99}
    for a in "AC":
        assert by_key[a + "/0-31"] == (58, 16, True, False, 2)
        assert by_key[a + "/12-31"] == (58, 16, True, True, 3)
    assert by_key["C/0-50"] == (58, 16, False, True, 2)
    assert by_key["C/12-50"] == (58, 16, True, True, 3)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
