"""Cross-check exterior messages and how well the dates tolerate changing supply."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = (Path(__file__).parent / "experiments" / "source_cone_geometry" / "arrivals"
        / "reciprocity" / "replies" / "pulses" / "echoes")


def test_no_ticket_number_needed_outside():
    reader = run_path(str(HERE / "outside.py"))
    tables, scores = reader["score"]()
    for pair, minimum in zip(tables, ((123, 307), (143, 320)), strict=True):
        assert [len(t) for t in pair] == [144, 963]
        assert all(len(options) == 1 for t in pair for options in t.values())
        assert tuple(reader["shortest"](t, side) for side, t in enumerate(pair)) == minimum
        # Independently rotate left while holding the right word fixed.
        # All three messages with the same low digit remain possible.
        for b in range(3):
            right = next(w for w, labels in pair[1].items() if labels == [(b, 0)])
            classes = Counter()
            for left in pair[0]:
                q, _ = reader["decode"](pair, left, right)
                classes.update(q)
            assert classes == {b+3*i: 48 for i in range(3)}
    assert len(scores) == 52
    targets = Counter()
    for key, counts in scores.items():
        assert counts["local", "correct"] == counts["relay", "correct"] == 106
        assert counts["prediction", "correct"] == 106*60
        if key not in [(False, b, 0) for b in range(3)]:
            targets.update(counts)
    for symbol, hits, errors in ((0, 7880, 207), (1, 205, 205)):
        assert targets["prediction", "distinct", symbol, "correct"] == hits
        assert targets["control", "distinct", symbol, "wrong"] == errors


def test_all_starting_doors_and_disjoint_detectors():
    proof = run_path(str(HERE / "exterior_proof.py"))
    a, b = proof["verify"]()
    assert a == [([243, 243, 168, 156, 144], 707, 113)]
    assert b == [([2187, 2187, 1704, 1190, 1057, 992, 973, 963, 963], 7978, n)
                 for n in (571, 203, 798)]
    outside = proof["O"]
    seen = set()
    for row in outside["rows"]():
        assert set(map(int, row["words"])) == {*outside["ROUTE"], 522, 527, 539}
        assert not set(outside["W"]) & set(map(int, row["contacts"]))
        seen.add(row["digest"])
    assert len(seen) == 52


def test_supply_counterexample_at_both_priorities():
    reader = run_path(str(HERE / "reserve.py"))
    rows = list(reader["rows"]())
    assert [row["reverse"] for row in rows] == [False, True]
    for row in rows:
        counts, damaged, first, total, scores, wrong = reader["check"](row)
        assert counts == [543, 526] and damaged == [140, 0]
        assert (first, total) == (719, 54)
        assert scores == {"old correct": 103, "unlisted": 48, "both correct": 154}
        assert wrong == [(712, 605), (806, 592), (809, 595)]
    # Exhaust the proposed domain and verify the first ambiguity at 57.
    def code(n, m):
        return (55*n+m) % 144, n % 321
    assert len({code(n, m) for n, m in product(range(338, 838), range(57))}) == 500*57
    assert code(338, 0) == code(659, 57)
    assert reader["possible"](code(659, 57)) == [(338, 0), (659, 57)]


def test_clock_selection_uses_ordinals_and_distinct_neighbours_change_supply():
    c = run_path(str(HERE / "cut_clock.py"))
    for row in c["rows"]():
        arms = c["devices"](row)
        sent, calls = c["match"](row, set().union(*arms.values()))
        books, _ = c["reports"](row)
        for u, book in books.items():
            assert {t-sent[calls[t-1][u]][2][527][2] for t in book} == {2}
        intakes = [dict(block) for incoming, block in c["B"]["blocks"](row, 524) if incoming]
        payers = Counter(v for block in intakes[100:600] for v in block)
        assert payers == {527: 500, 275: 309, 537: 472 if row["straight"] else 468}


def test_local_source_ratio_between_identified_issue_triples():
    reader = run_path(str(HERE / "branches.py"))
    for row in reader["rows"]():
        # Count entries directly from the book, independently of the phase reader.
        raw = bytes.fromhex(row["words"]["527"])
        issues = [i for i, x in enumerate(raw) if x % 8 < 3]
        start, stop = (issues[3*k-1] for k in (111, 753))
        for end in (start, stop):
            assert {x % 8 for x in raw[end-2:end+1]} == {0, 1, 2}
            assert raw[end+1] % 8 >= 3
        span = raw[start+1:stop+1]
        assert sum(x % 8 < 3 for x in span) == 1926
        assert len(span) - 1926 == (1739 if row["straight"] else 1737)

        for u in ("520", "524"):
            balance = 0
            for entry in bytes.fromhex(row["words"][u]):
                balance += 1 if entry % 8 >= 3 else -1
                assert 0 <= balance <= 3


def test_clock_table_threshold_and_credit_control():
    reader = run_path(str(HERE / "scale.py"))
    outs, absent, ecc, ticks = reader["certificate"]()
    assert outs == [[902, 903], [903], []] and absent == [903]
    assert ecc == {4: 416, 5: 495, 6: 196} and ticks == [2, 1]

    # Reconstruct the components independently by joining the indexed
    # rotations of just the initial histories in each opening.
    seen, histories = reader["pairs"]()
    assert len(seen) == 26
    for n, size in ((209, 1105), (210, 1106), (211, 1107)):
        parent = list(range(1107))

        def find(index):
            while parent[index] != index:
                index = parent[index]
            return index

        for seq in seen.values():
            i, j = seq[0]
            cycle, r = divmod(j-144, 321)
            for k in range(n-1):
                parent[find((i+k) % 144)] = find(144+321*cycle+(r+k) % 321)
        assert sum(find(p) == find(0) for p in range(1107)) == size

    a, b = histories[0, 0]
    assert a[371-144:371] == a[371:515]
    assert (a[371], b[371]) != (a[515], b[515])
