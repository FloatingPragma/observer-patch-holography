"""Read the T stamp first. Then pool just the neighbouring contact reports."""

from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(str(HERE.parent / "read.py"))
PI, book, read_books, signed = (prior[k] for k in ("PI", "read", "read_books", "signed"))
T, A, B, O, Z = (prior[k] for k in ("T", "A", "B", "RECEIVER", "Z"))
clocks = runpy.run_path(str(PI / "joint/prong_bearings/catchers/incidence/read_clocks.py"))
decode = runpy.run_path(str(HERE / "decode.py"))["decode"]
V, Q = 32676988, 32676874
NEIGHBOURS = A, O, B
LABELS = ((1, 2, 4, 8), (16, 8, 2, 1), (2, 4, 8, 16), (1, 2, 0, 8), (1, 2, 4, 0))


def from_page(copies):
    stamp = [credit for _, writer, credit in copies if writer == T]
    if not stamp:
        return None
    j, = stamp
    return signed(1 + j)


def reports(words, roster):
    """The reader cannot open T's book. Get three incoming and three outgoing counts."""
    sent, received = [], []
    for h in NEIGHBOURS:
        sides, payers = roster[str(h)]
        ops = [byte & 7 for byte in bytes.fromhex(words.get(str(h), ""))]
        sent.append(ops.count(sides.index(T)))
        received.append(ops.count(3 + payers.index(T)))
    return sent, received


def price(row, roster):
    """Use only the paid challenge on a separate copy for the held comparison."""
    local, paid = read_books(row["words"], roster)
    assert row["cost"] == 1 and sum(paid.values()) == row["free"] + 1
    assert len(local[T]) == sum(paid.values())
    hand = NEIGHBOURS.index(local[T][0][1])
    for i, (direction, peer, _) in enumerate(local[T]):
        assert direction == "out" and peer == NEIGHBOURS[(hand + i) % 3]
    return row["free"] + 1, hand


def free_check():
    data = book(HERE / "outside.json.gz")
    assert [p["priority"] for p in data] == [0, 1]
    for panel in data:
        roster = panel["roster"]
        assert roster[str(T)][0] == list(NEIGHBOURS)
        choices = set(product(product(range(3), repeat=4), range(1, 10)))
        history = defaultdict(list)
        count = 0
        for row in panel["runs"]:
            totals = reports(row["words"], roster)
            stock, first = decode(*totals)
            answers = reports(row["query"], roster)
            assert sum(answers[0]) == 0 and sum(answers[1]) == 1
            reply = answers[1].index(1)
            prediction = decode(*totals, reply)
            measured = price(row["price"], roster)
            assert prediction == measured == (row["units"], row["doors"][0])
            assert stock == measured[0]
            if first is not None:
                count += 1
                assert first == measured[1]
            choices.remove((tuple(row["doors"]), stock))
            # Exclusion control: grant all other compact journals to the reader.
            key = tuple(sorted((k, v) for k, v in row["words"].items() if int(k) != T))
            history[key].append(signed(sum(measured)))
            _, query = read_books(row["query"], roster)
            assert query == {(T, NEIGHBOURS[reply], 0): 1}
            doors = dict(zip((T, A, O, B), row["doors"], strict=True))
            local = clocks["verify"](row, roster, {}, NEIGHBOURS, [T] * stock)
            for h, events in local.items():
                peers = [v for op, v, _ in events if op == "out"]
                if peers:
                    assert peers[0] == roster[str(h)][0][doors.get(h, 0)]
        assert not choices and count == 452
        assert Counter(len(set(g)) for g in history.values()) == {1: 404, 2: 44, 3: 25}
        assert sum(len(g) for g in history.values() if len(set(g)) > 1) == 241


def contact_check(row, roster, q, offsets, signatures):
    """Read the three predictions before disclosing the task prices."""
    copies = row["pages"]
    guesses = [from_page(copies[str(h)]) for h in (O, B)]
    sent, received = reports(row["tail"], roster)
    # O and B already received once each before the free release. A is next.
    received[1] += 1
    received[2] += 1
    estimate, inferred = decode(sent, received)
    assert inferred in (None, 1)
    target = signed(estimate + 1)

    role, x, labels = row["role"], row["level"], row["labels"]
    active = [u for u, enabled in ((A, x > 0), (B, x >= 0)) if enabled and role != "direct"]
    grants = [T] * (4 + x if role == "direct" else 3)
    for u in (A, B):
        grants += [u] * 3 if u in active else [v for v in roster[str(u)][0] if v != T]
    grants.extend([Z] * (9 - len(grants)))
    extra = [V, A, A, Q] + {"local": [T] * 3, "park": [Z] * 3}.get(role, [])
    assert grants == row["grants"] and extra == row["extra"]
    assert [r[0] for r in row["release"]] == ([B, A] if row["flip"] else [A, B])
    for h, status, words in row["release"]:
        assert status == (0 if h in active else 8)
        _, sends = read_books(words, roster)
        assert sends == ({} if status else {(h, T, 0): 1})

    stamps = dict(zip((V, T, O, Q), labels, strict=True))
    mark = labels[0] + labels[1]
    all_words = row["before"].copy()
    for receiver, (author, status, issued) in zip((O, B), row["issues"], strict=True):
        assert author == T and status == 0
        assert read_books(issued, roster)[1] == {(T, receiver, mark): 1}
        for h, fragment in issued.items():
            all_words[h] = all_words.get(h, "") + fragment
    before, _ = read_books(all_words, roster)
    j = len(active) + 1
    assert before[T][-3:] == [("in", A, labels[0]), ("out", O, mark), ("out", B, mark)]
    assert before[O] == [("in", T, mark)]
    assert sum(op == "in" for op, _, _ in before[B]) == 2
    assert clocks["retained"](before, stamps) == copies
    assert copies[str(T)] == [[mark, T, j]]
    for h, events in row["tail"].items():
        all_words[h] = all_words.get(h, "") + events
    local = clocks["verify"]({"words": all_words, "pages": row["settled"]},
                             roster, stamps, [A, B], grants + extra)
    assert local[T][j:j + 3] == [("out", h, mark) for h in (O, B, A)]
    assert next(op for op, peer, _ in read_books(row["tail"], roster)[0][A] if peer == T) == "in"
    assert estimate == 5 + x + 3 * (role == "local")
    assert len(row["panels"]) == 3
    for i, cut in enumerate(row["panels"]):
        sides = prior["assay"](cut["doors"], roster, offsets)
        assert len(sides) == 85
        n, hand = price(cut["prices"][str(T)], roster)
        assert (n, hand) == (estimate - i, (1 + i) % 3)
        assert signed(sides[T] + n * q[T]) == x == target
        # The complete door comparison at fixed x is unchanged by silent funding.
        assert signatures.setdefault((i, x), sides) == sides
        for h, comparison in cut["prices"].items():
            read_books(comparison["words"], roster)

    for k, guess in enumerate(guesses):
        assert guess == (signed(1 + j) if labels[2 + k] else None)
    if all(labels):
        for h in (O, B, 32676882, 32676894):
            assert [mark, T, j] in row["settled"][str(h)]
        return "match" if guesses == [x, x] else "miss"
    return "abstain"


def main():
    free_check()
    original = book(PI / "joint/recurring_charge/books.json.gz")
    cases = book(HERE / "books.json.gz")
    assert [p["priority"] for p in cases] == [0, 1]
    for panel in cases:
        scores, signatures = Counter(), {}
        roster = panel["roster"]
        q, offsets = prior["meter"](roster, original["support"], original["reporters"])
        assert [q.get(u, 0) for u in (T, A, O, B)] == [1, 0, 0, 0]
        assert offsets[T] == [0, 1, 2]
        settings = set(product(("live", "direct", "park", "local"), (-1, 0, 1), LABELS, (0, 1)))
        for row in panel["runs"]:
            settings.remove((row["role"], row["level"], tuple(row["labels"]), row["flip"]))
            scores[contact_check(row, roster, q, offsets, signatures)] += 1
        assert not settings and scores == {"match": 60, "miss": 12, "abstain": 48}
    print("Both priorities. 1,458 free openings resolved after one query where needed.")
    print("Three-neighbour sign agrees at all 720 cuts. Date alone misses 24 direct cases.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
