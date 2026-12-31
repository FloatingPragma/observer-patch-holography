"""Two local detectors, then the release audit. Only settled books enter."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read(chart, u, tape, count=6):
    """First complete intake and issue groups in their own book order."""
    rows = ([], [])
    for incoming, group in groupby(bytes.fromhex(tape), lambda x: (x & 7) >= 3):
        which = int(incoming)
        assert which == (u + sum(map(len, rows))) % 2
        block = []
        for byte in group:
            slot = (byte & 7) - 3*which
            assert 0 <= slot < 3
            block.append((chart[u][which][slot], byte >> 3))
        rows[which].append(block)
        if all(len(side) == count for side in rows):
            break
    assert all(len(side) == count for side in rows)
    assert sum(map(len, rows[0]+rows[1])) < len(bytes.fromhex(tape))
    return rows


def zero(intakes, peer):
    """Use only the record at 0. Return zero for six undisturbed marks."""
    credit = 0
    gap = 0
    for i, block in enumerate(intakes, 1):
        payers = [h for h, bits in block]
        assert payers.count(7) == 1
        mark = peer[credit + payers.index(7)]
        if mark == 3*i-1 and not gap:
            gap = i
        assert mark == 3*i - bool(gap)
        credit += len(payers)
    return gap


def missing(intakes, payer):
    gaps = [i for i, row in enumerate(intakes, 1) if payer not in dict(row)]
    assert len(gaps) <= 1
    return gaps[0] if gaps else 0


def path(t, detour, first):
    if not first:
        return []
    if first == 25:
        branch = [25]
    elif first == 15:
        branch = [15, 10, 27, 30, 25]
    else:
        assert first == t+19
        branch = [t+19, t+28] + ([t+31, t+24, t+3, t+6] if detour else []) + [t+5]
    return [12, *branch, 2, 7]


def audit(chart, books, route, spare):
    """Follow every lost edge, then match the actual full and shortened books."""
    loss = {}
    if route:
        for i, edge in enumerate(zip(route, route[1:])):
            loss[edge] = i//2
        if not spare:
            loss[7, 4] = len(route)//2 - 1
    for u, (out, inc) in books.items():
        doors, priority = chart[u]
        assert sorted(doors) == priority and min(priority) >= 0
        start = doors.index(out[0][0][0])
        for i, (sent, received) in enumerate(zip(out, inc, strict=True)):
            expected = [v for v in doors if loss.get((u, v)) != i]
            assert sorted(v for v, _ in sent) == sorted(expected)
            assert [v for v, _ in sent] == [doors[(start+j) % 3] for j in range(len(expected))]
            start += len(sent)
            assert [v for v, _ in received] == [v for v in priority if loss.get((v, u)) != i]
            for v, bits in sent:
                if v in books:
                    assert dict(books[v][1][i])[u] == bits
            for v, bits in received:
                if v in books:
                    assert dict(books[v][0][i])[u] == bits


def brackets(books):
    """The first six receipt groups alternate strictly between 7 and 0."""
    for u, v in ((7, 0), (0, 7)):
        out, inc = books[u]
        assert all(block[0][0] == v for block in inc)
        assert all(v in dict(block) for block in out)
        assert len(inc[0]) == len(inc[-1]) == 3
        assert all(len(block) == 3 or (u == 7 and list(dict(block)) == [0, 4])
                   for block in inc)
    # Each direction has an interior full group strictly enclosed by the
    # last receipt of the previous peer group and the first of the next.
    assert any(len(row) == 3 for row in books[7][1][1:-1])


def compare(t, chart, words):
    """Check the six references and propagate equal gaps along the quiet path.

    A gap is named by sender, receiver and ordinal of the first payment.
    Subtract repeated local passage equations. Each subtraction equates
    one gap between incoming payments with one between outgoing payments.
    """
    refs = [t+1, 0, 2*t+1, 2*t+6, 2*t+3, 2*t+24]
    groups = {u: read(chart, u, words[str(u)], 7) for u in refs}
    edges = {}
    same_bits = True
    for u, (out, inc) in groups.items():
        # An even sender issues once before its first intake.
        offset = 1 - u % 2
        for seq in (inc[:6], out[offset:offset+6]):
            assert len(seq[0]) == len(dict(seq[0])) == 3
            assert all(list(dict(row)) == list(dict(seq[0])) and len(row) == 3 for row in seq)
            same_bits &= all(row == seq[0] for row in seq)
        for i in range(1, 6):
            for (p, _), (k, _) in product(inc[i-1], out[i-1+offset]):
                a, b = (p, u, i), (u, k, i+offset)
                edges.setdefault(a, set()).add(b)
                edges.setdefault(b, set()).add(a)
        for v in set(refs) & set(chart[u][0]):
            for i, block in enumerate(out[:6+offset]):
                assert dict(groups[v][1][i])[u] == dict(block)[v]

    w = 2*t+3
    reached = set()
    todo = [(t+1, 0, 1)]
    while todo:
        edge = todo.pop()
        if edge not in reached:
            reached.add(edge)
            todo.extend(edges[edge] - reached)
    # No response equation at 7 or 4. In particular the first outgoing
    # payment of 0 predates its first receipt, so skip that initial gap.
    for u, v in ((7, 0), (0, 7), (4, w), (w, 4), (2*t+24, w)):
        for i in range(2 if u == 0 else 1, 6):
            assert (u, v, i) in reached
    return same_bits


def load():
    raw = (HERE / "vacancy.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == "78e6dc651368d3d182d960bf19a3a16570df5d095413784e8849704351413d4d"
    return json.loads(gzip.decompress(raw))


def main():
    data = load()
    assert set(data) == {"2", "3", "4"}
    scores, histories = Counter(), set()
    for level, dataset in data.items():
        t = 2 * 4**int(level)
        chart = {int(k): v for k, v in dataset["chart"].items()}
        rows = dataset["rows"]
        assert len(rows) == 32
        for seed in (1477, 4129):
            original = set()
            for detour, first, spare in product((0, 1), (0, 25, t+19, 15), (0, 1)):
                row = rows[f"{seed}/{detour}/{first}/{spare}"]
                histories.add(row["sha256"])
                words = row["words"]
                books = {h: read(chart, h, words[str(h)]) for h in chart}
                guess = zero(books[0][1], row["peer"])
                seen = missing(books[4][1], 7)
                assert seen == (0 if spare else guess)
                assert missing(books[7][1], 2) == guess
                route = path(t, detour, first)
                assert guess == len(route)//2
                audit(chart, books, route, spare)
                brackets(books)
                assert compare(t, chart, words) == (level != "2")
                original.add(bytes.fromhex(words["0"])[:36])
                scores[guess, seen] += 1
            assert len(original) == (2 if level == "2" else 1)
            assert len({bytes(x & 7 for x in word) for word in original}) == 1
    assert len(histories) == 96
    assert scores == {(0, 0): 24, (2, 0): 12, (2, 2): 12, (3, 3): 6, (3, 0): 6,
                      (4, 4): 12, (4, 0): 12, (5, 5): 6, (5, 0): 6}
    print(scores)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
