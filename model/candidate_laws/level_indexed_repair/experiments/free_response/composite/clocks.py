"""Count delivered clock marks independently, from the two ends of each payment."""

from collections import Counter
from functools import lru_cache
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
inquiry = runpy.run_path(str(HERE / "reply.py"))
lab, study, design = (inquiry[key] for key in ("lab", "study", "design"))
contacts, working, stock = (lab[key] for key in ("contacts", "working", "stock"))


def trace(raw, roster, pair):
    """Trace a receipt back to its issue. An issue never reads the payee's book."""
    logs = {int(i): bytes.fromhex(text) for i, text in raw.items()}
    p, v = pair

    @lru_cache(None)
    def marks(u, n):
        if not n:
            return 0, 0
        a, b = marks(u, n - 1)
        word = logs[u][n - 1]
        if word < 3:
            return a, b
        payer = roster[str(u)][1][word - 3]
        code = contacts(payer).index(u)
        index = logs[u][:n - 1].count(word)
        sent = [i for i, w in enumerate(logs[payer]) if w == code]
        x, y = marks(payer, sent[index])
        return max(a, x) + (u == p), max(b, y) + (u == v)

    result = [[marks(u, j + 1)[other] for j, word in enumerate(logs.get(u, ())) if word >= 3]
              for u, other in ((p, 1), (v, 0))]
    marks.cache_clear()
    return logs, result


def decode(row, names, roster):
    pair = names[design["P"]], names[design["V"]]
    logs, credits = trace(row[0], roster, pair)
    assert credits == row[1:]
    return logs


def local(words, foreign, ports, opening, first, receiver):
    """Only P's two receipts, its intervening issue and the credit on each receipt."""
    sequence = bytes([3 + ports.index(first), opening, 3 + ports.index(receiver)])
    plain = words[:3] == sequence
    return plain, plain and foreign[:2] == [0, 2]


def score(row, names, roster):
    logs = decode(row, names, roster)
    d, p, q = (names[design[key]] for key in ("D", "P", "Q"))
    plain, found = local(logs.get(p, b""), row[1], roster[str(p)][1],
                         contacts(p).index(d), names[32674341], d)
    # Reveal D only to check the prediction. Both receipts precede its first issue.
    first = logs.get(d, b"")[:2]
    assert found == (len(first) == 2 and min(first) >= 3 and
                     {roster[str(d)][1][k - 3] for k in first} == {p, q})
    if found:
        assert row[2][:3] == [0, 0, 1]
    return plain, found


def delayed(rows, names, edges, roster, priority, original):
    """One unit moves alone until the second admission. Two idle visits clear it."""
    sources = design["SOURCES"]
    assert set(rows) == set(map(str, sources))
    outcomes = Counter()
    for x in sources:
        series = rows[str(x)]
        assert len(series) == (names[x] % 2) + first_length(names[x], edges) + 2
        for gap, cases in enumerate(series, 1):
            for y, row in zip(sources, cases, strict=True):
                inputs = [names[x], names[y]]
                raw = dict(grants=inputs, books=row[0])
                logs = study["replay"](raw, edges, roster, priority, {}, mode=gap)
                plain, found = score(row, names, roster)
                assert found == ((x, y) == design["DOUBLE"] and gap in (3, 4))
                outcomes[plain, found] += 1
                if (x, y) == design["DOUBLE"]:
                    p = names[design["P"]]
                    if found:
                        different = {int(i) for i in row[0].keys() | original[0].keys()
                                     if row[0].get(i) != original[0].get(i)}
                        assert different == {names[x]} and row[1:] == original[1:]
                        (paid, sign), = lab["meetings"](logs, roster, names[design["D"]], inputs)
                        assert sum(paid.values()) == 14 and sign == {
                            names[design["V"]]: 1, names[design["P"]]: 2, names[design["Q"]]: 2
                        }
                    if gap <= 2:
                        assert min(logs[p][:2]) >= 3
                        assert row[1:] == [[2 * priority, 2], [0, 0, 2]]
                    if gap >= 5:
                        assert plain and row[1:] == [[0, 0], [0, 0, 1]]
    return outcomes


def first_length(u, edges):
    counts = Counter()
    while u in edges:
        ring = contacts(u)
        k = (ring.index(edges[u]) + counts[u]) % 3
        counts[u] += 1
        u = ring[k]
    return sum(counts.values())


def prepayment(cases, names, edges, roster, priority):
    a, b, c = 32674318, 32674315, 32674330
    w, u, v = (names[i] for i in (32674362, 32674367, 32674355))
    assert stock[w] == stock[a] == 2 and b not in stock and u not in stock
    assert {a, b, c}.isdisjoint(set(edges).union(*(contacts(i) for i in edges)))
    assert len(cases) == 2
    for paid, (prep, trials) in enumerate(cases):
        # Both cost three grants. Initially u, b, c are vacant. Only a and
        # w differ in first door after funding. b pays c in both preparations.
        moves = ((w, u) if paid else (a, b), (b, c))
        logs = decode(prep, names, roster)
        assert logs.keys() == set(sum(moves, ()))
        assert sum(map(len, logs.values())) == 4
        for i, j in moves:
            assert logs[i][-1] == contacts(i).index(j)
            assert logs[j][0] == 3 + roster[str(j)][1].index(i)
        ready = edges.copy()
        if paid:
            ready[w] = names[32674347]
            assert contacts(w)[(contacts(w).index(u) + 1) % 3] == ready[w]

        def strip(row):
            words = decode(row, names, roster)
            assert all(words[i].startswith(prefix) for i, prefix in logs.items())
            return {i: word[len(logs.get(i, ())):] for i, word in words.items()
                    if word != logs.get(i, b"")}

        for pair, (normal, (prefix, asked)) in zip(inquiry["PAIRS"], trials, strict=True):
            double = pair == design["DOUBLE"]
            grants = [names[i] for i in pair]
            books = strip(normal)
            raw = dict(grants=grants, books={str(i): word.hex() for i, word in books.items()})
            assert study["replay"](raw, ready, roster, priority, {}) == books
            assert score(normal, names, roster)[1] == double
            if paid and not double:
                assert prefix is None and normal == asked and v not in books
                continue
            start, end = strip(prefix), strip(asked)
            assert all(end[i].startswith(word) for i, word in start.items())
            trial = {str(i): [len(start.get(i, ())), word.hex()] for i, word in end.items()}
            dest, result = inquiry["replay"](ready, names, grants, roster, "ask", trial)
            assert dest == (u if double and not paid else names[32674347])
            assert result == books[names[design["D"]]]
            assert score(asked, names, roster)[1] == double


def verify():
    data = study["book"](HERE / "clocks.json.gz")
    original = study["book"](HERE / "aperture.json.gz")
    assert len(data["rosters"]) == 2
    counts, gaps = Counter(), Counter()
    for priority, roster in enumerate(data["rosters"]):
        for u, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(u))
            assert payers == sorted(filter(working, doors), reverse=bool(priority))
        for key, names, edges in design["mounts"]():
            label = f"{key}/{priority}"
            rows = data["data"].pop(label)
            previous = original["data"][label]["slate"]
            together = rows.pop("together")
            for pair, row, before in zip(lab["SLATE"], together, previous, strict=True):
                assert row[0] == before["books"]
                assert before["grants"] == [names[i] for i in pair]
                plain, found = score(row, names, roster)
                assert found == (pair == design["DOUBLE"])
                counts[plain, found] += 1
            if names[design["D"]] in lab["POSITIVE"]:
                prepayment(rows.pop("prepay"), names, edges, roster, priority)
            if names[design["D"]] == 32676953:
                original_double = together[lab["SLATE"].index(design["DOUBLE"])]
                gaps.update(delayed(rows.pop("delayed"), names, edges, roster, priority,
                                    original_double))
            assert not rows
    assert not data["data"]
    return dict(counts), dict(gaps)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
