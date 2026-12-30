"""Audit the fixed aperture using only the two sides of each measured ticket."""

from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
design = runpy.run_path(str(HERE / "aperture.py"))
study = design["study"]
contacts, working, stock = (study[k] for k in ("contacts", "working", "Q"))
SPLIT, DOUBLE = design["SPLIT"], design["DOUBLE"]
SLATE = tuple(combinations_with_replacement(design["SOURCES"], 2))
POSITIVE = {32676953, 32670721, 32674381}


def meetings(books, roster, d, grants):
    """Two incoming tickets without an intervening debit give both jobs."""
    words = books.get(d, b"")
    for j in range(1, len(words)):
        if min(words[j - 1:j + 1]) < 3:
            continue
        count = sum(code >= 3 for code in words[:j + 1])
        tickets = study["past"](books, roster, d, count)
        funds, signs = Counter(grants), Counter()
        for u in grants:
            signs[u] += stock.get(u, 0)
        for (u, v), n in tickets.items():
            funds[u] -= n
            funds[v] += n
            gain = n * stock.get(v, 0)
            signs[u] -= gain
            signs[v] += gain
        assert {u: n for u, n in funds.items() if n} == {d: 2}
        yield tickets, study["sparse"](signs)


def read(row, edges, roster, priority, grants):
    assert row["grants"] == grants
    return study["replay"](row, edges, roster, priority, {})


def measurements(rows, names, edges, roster, priority):
    d, p, q, t, v = (names[design[s]] for s in ("D", "P", "Q", "T", "V"))
    near = study["ball"](d, 2)
    assert len(near) == 10
    sign = 1 if d in POSITIVE else 2
    assert {names[u] for u in SPLIT + DOUBLE} <= study["ball"](d, 3) - near
    assert rows["SPLIT"]["cold"] == rows["DOUBLE"]["cold"]
    expected = {}
    local = {}
    for n, row in zip((2, 3), rows["local"], strict=True):
        words = read(row, edges, roster, priority, [d] * n)[d]
        assert all(w < 3 for w in words[:n])
        local[n] = [contacts(d)[w] for w in words[:n]]
    assert local == {2: [p, q], 3: [p, q, t]}

    for label, pair, count, size in (("DOUBLE", DOUBLE, 2, 14), ("SPLIT", SPLIT, 3, 18)):
        raw = rows[label]
        grants = [names[i] for i in pair]
        assert raw["grants"] == grants
        cuts, logs = study["charged_cuts"]([raw], edges, roster)
        index, = [j for j, cut in enumerate(cuts) if cut[0] == {d: 2}]
        _, delta, tickets, credits, panel = cuts[index]
        assert credits[d] == count and sum(tickets.values()) == size
        last = sorted((p, q), reverse=bool(priority))
        ordered = ([t] if pair == SPLIT else []) + last
        assert study["readout"](logs, d, roster)[:count] == [(u, 0) for u in ordered]
        assert logs[d][:2 * count - 2].count(contacts(d).index(p)) == count - 2
        if pair == SPLIT:
            assert study["readout"](logs, q, roster)[0] == (names[32676943], 0)
            assert logs[q][1] == contacts(q).index(d)
        assert [bid[0] for bid in panel[str(d)][:3]] == [0, 0, 1]
        assert list(meetings(logs, roster, d, grants)) == [(tickets, delta)]
        assert sum(delta.values()) % 3 == (sign if pair == SPLIT else 3 - sign)
        inner = {p: 3 - sign, q: 3 - sign}
        inner.update({d: sign, t: 3 - sign} if pair == SPLIT else {v: sign})
        assert {u: c for u, c in delta.items() if u in near} == inner
        assert not set(grants) & near
        exits = local[count][-2:]
        assert cuts[index + 1][2] - tickets == Counter((d, x) for x in exits)
        assert cuts[index + 1][0] == dict.fromkeys(exits, 1)
        expected[pair] = logs, set(delta) <= near

    reports = {}
    caught = []
    matches = Counter()
    for pair, row in zip(SLATE, rows["slate"], strict=True):
        grants = [names[i] for i in pair]
        books = read(row, edges, roster, priority, grants)
        if pair in expected:
            assert books == expected[pair][0]
        reports[pair] = books
        for _, changes in meetings(books, roster, d, grants):
            caught.append((pair, changes.keys() <= near))
        # Compare positive prefixes. A missing receipt is never a clock reading.
        word = books.get(d, b"")
        for launch, length in ((DOUBLE, 2), (SPLIT, 4)):
            if word[:length] == expected[launch][0][d][:length]:
                assert pair == launch
                matches[launch] += 1
        if books.get(q, b"")[:2] == expected[SPLIT][0][q][:2]:
            assert pair == SPLIT
            matches["split at Q"] += 1
    assert matches == {DOUBLE: 1, SPLIT: 1, "split at Q": 1}
    assert len(caught) == 10
    assert sorted(pair for pair, inside in caught if inside) == sorted(
        pair for pair, (_, inside) in expected.items() if inside
    )
    ref = reports[DOUBLE]
    witness = names[32676955]
    intro = reports[SPLIT][witness][:2]
    assert set(intro) == {3 + roster[str(witness)][1].index(names[u])
                          for u in (32676938, 32676948)}
    assert [pair for pair, log in reports.items() if log.get(witness, b"")[:2] == intro] == [SPLIT]
    tied = {pair for pair, log in reports.items()
            if all(log.get(i) == ref.get(i) for i in near - {d})}
    assert tied == {DOUBLE, (32674360, 32674364), (32674364, 32674367)}
    for pair in tied - {DOUBLE}:
        if d in POSITIVE or 32674367 in pair:
            assert sum(stock.get(names[u], 0) for u in pair) % 3 == sign
        assert reports[pair][d][1] < 3 <= ref[d][1]
    alternative = reports[32674364, 32674367]
    assert {u for u in ref.keys() | alternative.keys() if ref.get(u) != alternative.get(u)} == {
        d, names[32674364], names[32674367], names[32674362]
    }
    assert names[32674362] not in ref and alternative[names[32674362]]
    return tuple(expected[pair][1] for pair in (SPLIT, DOUBLE))


def verify():
    data = study["book"](HERE / "aperture.json.gz")
    assert len(data["rosters"]) == 2 and len(SLATE) == 190
    results = {}
    for priority, roster in enumerate(data["rosters"]):
        for name, (doors, payers) in roster.items():
            assert tuple(doors) == contacts(int(name))
            assert payers == sorted(filter(working, doors), reverse=bool(priority))
        for key, names, edges in design["mounts"]():
            row = data["data"].pop(f"{key}/{priority}")
            result = measurements(row, names, edges, roster, priority)
            assert all(result) == (names[design["D"]] in POSITIVE)
            assert results.setdefault(key, result) == result
    assert not data["data"] and len(results) == 12
    return Counter(results.values())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(sorted(verify().items()))
