"""Check native threshold controls and the two committed counts at both readers."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "local_past.py"))
A, C, T = P["A"], P["C"], P["T"]
D = A["D"]
INDEX = {u: j for j, u in enumerate(D)}
DIGEST = "bc65c1f7427966a35bf89b09e9c5b24abb15dd73b856cf2c39b90b6349c69ae9"
INTERIOR = "2083006d15ffd4e0b01ae78f90c3d8acfa5150e6dfd36a91f08a6bddfdb6fb2f"


def read():
    return C["read"](HERE / "local_probe.json.gz", DIGEST)


def reconstruct(books, opening, raw, samples):
    """Propagate the opening marks through matched issues and receipts."""
    arcs = T["predecessors"](books)
    marks = {(u, 0): tuple(pair) for u, pair in zip(books, opening[1], strict=True)}
    seen = {19: 0, 40: 0}
    for u, i in TopologicalSorter(arcs).static_order():
        a, b = marks[u, i - 1]
        if books[u][i - 1] > 0:
            x, y = marks[arcs[u, i][-1]]
            a, b = max(a, x), max(b, y)
            if u == 19:
                assert raw[0][seen[19]] == b
                seen[19] += 1
                a = 121 + seen[19]
            if u == 40:
                assert raw[1][seen[40]] == a
                seen[40] += 1
                b = 122 + seen[40]
        marks[u, i] = a, b
    assert list(seen.values()) == list(map(len, raw))
    for positions, known in samples:
        assert [list(marks[u, positions[INDEX[u]]]) for u in (23, 40)] == known
    return marks, arcs


def replay(rev, opening, record):
    (n, end, prior, wait, extra), samples, words, raw = record
    r = A["W"]["Replay"](opening, rev, 21, n, 38, n)
    if prior >= 0:
        r.run(prior)
        r.stock[40 if prior else 10] += 1
    r.run(end - max(0, prior))
    for i, (positions, known) in enumerate(samples):
        assert positions == list(map(len, r.words.values()))
        assert known == [r.known[u] for u in (23, 40)]
        if i == wait:
            for u in extra:
                r.stock[u] += 1
        if i < 3:
            r.step()
    assert all(r.full.values()) and r.finish().report() == (words, raw)
    books = T["P"]["decode"](words, rev)
    marks, arcs = reconstruct(books, opening, raw, samples)
    b = books[23]
    stops = [
        i for i in range(1, len(b) + 1) if i == len(b) or (b[i - 1] > 0) != (b[i] > 0)
    ]
    assert stops[end - 1 : end + 3] == [pos[INDEX[23]] for pos, _ in samples]
    labels = [
        (tuple(b[i - 2 : i]), pair[0])
        for i, (_, pair) in zip(stops[end - 1 : end + 3], samples, strict=True)
    ]
    return labels, (books, marks, arcs)


def further_comparison(rev, trial, late, first, a, b, independent):
    """Remote readings inferred from the books and separately sampled for N=40."""
    (n, end, _, _, _), _, words, raw = trial
    if end == 21:
        assert words[INDEX[40]][:20] == late[2][INDEX[40]][:20]
        assert words[INDEX[40]][20:22] != late[2][INDEX[40]][20:22]
        assert raw[0][:6] == late[3][0][:6]
        assert (raw[0][6], late[3][0][6]) == (127, 128)
        return
    assert [u for u in D if words[INDEX[u]] != late[2][INDEX[u]]] == [23]
    assert raw == late[3]
    for u in (3, 10, 19, 40):
        assert all(a[1][u, i] == b[1][u, i] for i in range(1, len(a[0][u]) + 1))
    for u, i in ((38, 80 - int(rev)), (21, 81), (8, 51)):
        assert all(a[1][u, j] == b[1][u, j] for j in range(1, i))
        for (books, marks, arcs), stamp in ((a, 130), (b, first[1])):
            stop = 80 if u == 38 else i
            assert books[u][stop - 1] > 0 and books[u][stop] <= 0
            assert marks[u, stop] == (129 if u == 8 else 126, stamp)
            payer = {38: 23, 21: 38, 8: 21}[u]
            sender = arcs[u, i][-1]
            assert sender[0] == payer and marks[sender][1] == stamp
    if n == 40:
        for menu, (books, marks, _) in ((trial[0], a), (late[0], b)):
            readings = []
            for u in (38, 21, 8, 3, 10):
                word = books[u]
                readings.append(
                    [
                        [i, *marks[u, i]]
                        for i, v in enumerate(word, 1)
                        if v > 0 and (i == len(word) or word[i] <= 0)
                    ]
                )
            assert [menu, readings] in independent


def group(rev, opening, records, independent):
    ref, _, _, following, late, _, _ = records
    n, end, prior = ref[0][:3]
    threshold = 1 if prior > 0 else 2
    pulse = [40] * threshold
    assert [r[0] for r in records] == [
        [n, end, prior, wait, extra]
        for wait, extra in [
            (0, []),
            (0, [40]),
            (0, [40, 40]),
            (1, pulse),
            (2, pulse),
            (0, [21, 38] * 3),
            (0, [19, 8, 21, 38] * 3),
        ]
    ]
    readings, traces = zip(*(replay(rev, opening, r) for r in records), strict=True)
    early = end == 21
    first = [123, 126] if early else [126, 128 if prior in (25, 26, 27, 28) else 129]
    returned = [123, 127] if early else [126, 130]
    assert [pair for _, pair in readings[0]] == [first] * 4
    assert all(row[:2] == readings[0][:2] for row in readings)
    assert all(readings[i] == readings[0] for i in (4, 5, 6))
    if threshold == 2:
        assert readings[1] == readings[0]
    assert readings[threshold][2:] == [
        ((40, 38) if rev else (38, 40), returned),
        ((-40, -10) if early else (-38, -40), returned),
    ]
    assert readings[threshold][2][0] != readings[0][2][0]
    for i in range(threshold, 4):
        assert readings[i] == readings[threshold]
        _, samples, _, raw = records[i]
        assert samples[3][1][1] == [returned[0], returned[1] + 1]
        assert raw[1][5 if early else 8] == returned[0]

    # 40 has no posting distinguishing the three cuts at admission.
    def local(record):
        (_, _, _, delay, _), samples, words, _ = record
        at, known = samples[delay]
        return bytes.fromhex(words[INDEX[40]])[: at[INDEX[40]]], known[1]

    now = records[threshold]
    assert local(now) == local(following) == local(late)
    prefix, pair = local(now)
    assert len(prefix) == (10 if early else 16 + int(prior > 0)) and pair == returned
    assert now[1:] == following[1:]
    further_comparison(rev, now, late, first, traces[threshold], traces[4], independent)


def check():
    grants = C["read"](HERE / "external.json.gz", C["EXT"]["DIGEST"])
    data = read()
    assert [k for k, *_ in data] == [[rev, 0, 0, 1, 113, 118] for rev in (False, True)]
    supplement = C["read"](HERE / "local_probe_marks.json.gz", INTERIOR)
    for row, plain, late, other in zip(
        data, A["read"](), grants, supplement, strict=True
    ):
        assert row[:2] == plain[:2] == late[:2]
        key, opening, *records = row
        assert key == other[0] and len(other) == 13
        assert opening[0] == [121, 122] and len(records) == 112
        i = 0
        for n in (40, 60):
            for end, priors in ((21, (-1, 0)), (33, (-1, 25, 26, 27, 28, 29))):
                for prior in priors:
                    menu, _, words, raw = records[i]
                    assert menu[:3] == [n, end, prior]
                    if prior > 0:
                        assert any(
                            (x, y, w, m) == (n, prior, words, raw)
                            for x, y, _, w, m in late[2:]
                        )
                    else:
                        assert [
                            [21, n, 38, n, 10, int(prior == 0)],
                            words,
                            raw,
                        ] in plain[2:]
                    group(key[0], opening, records[i : i + 7], other[1:])
                    i += 7
        assert i == len(records)
    print("224 native branches, all controls, marks and both timing comparisons agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
