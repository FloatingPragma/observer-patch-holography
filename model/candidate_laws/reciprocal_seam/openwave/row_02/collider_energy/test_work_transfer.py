"""Check conditional work predictions, all meter directions and source integrity."""

from itertools import combinations, product
from hashlib import sha256
import json
from pathlib import Path
import tempfile
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_02.collider_energy import measure as m


def forward(stock, bookings, held=()):
    """Direct stock/energy oracle on an undirected enrolled graph."""
    stocks = list(stock)
    graph = set(bookings)

    def bonds():
        return sum(abs(stocks[i] - stocks[j]) == 2 for i, j in graph)

    payments = {}
    for k, (i, j) in enumerate(bookings):
        if abs(stocks[i] - stocks[j]) == 2 and k not in held:
            before = bonds()
            stocks[i] = stocks[j] = 1
            payments[k] = before - bonds()
    return payments, stocks, bonds()


class WorkTransfer(unittest.TestCase):
    def test_json_checkout_endings_and_byte_exact_compressed_transport(self):
        canonical = b'{\n  "reading": 1\n}\n'
        digest = sha256(canonical).hexdigest()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "manifest.json"
            for newline in (b"\n", b"\r\n"):
                path.write_bytes(canonical.replace(b"\n", newline))
                self.assertEqual(m.pinned(path, digest), canonical)
            path.write_bytes(canonical.replace(b"1", b"2"))
            with self.assertRaisesRegex(ValueError, "checksum"):
                m.pinned(path, digest)
            path = path.with_suffix(".json.gz")
            packed = b"\x1f\x8b\x08\x00\x00\r\n\xff"
            exact = sha256(packed).hexdigest()
            path.write_bytes(packed)
            self.assertEqual(m.pinned(path, exact), packed)
            path.write_bytes(packed.replace(b"\r\n", b"\n"))
            with self.assertRaisesRegex(ValueError, "checksum"):
                m.pinned(path, exact)

    def test_exact_receipt_and_tampering(self):
        raw = m.pinned(m.HERE / "observations.json", m.OBSERVATIONS)
        fitted = m.run(json.loads(raw))
        self.assertTrue(m.matches(m.HERE / "result.json", fitted))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "observations.json"
            path.write_bytes(raw + b" ")
            with self.assertRaisesRegex(ValueError, "checksum"):
                m.pinned(path, m.OBSERVATIONS)

    def test_one_price_subsets_and_changed_schedule(self):
        edges = list(combinations(range(4), 2))
        two_or_more = 0
        # All 64 labeled undirected four-home graphs, two reverse orders, and
        # all sharp initial stocks. Check every nonempty subset of qualifying births.
        for size in range(len(edges) + 1):
            for graph in combinations(edges, size):
                for order in {graph, graph[::-1]}:
                    for stock in product(range(3), repeat=4):
                        baseline, final, bond = forward(stock, order)
                        eligible = [k for k, price in baseline.items() if price == 1]
                        for k in range(1, len(eligible) + 1):
                            for held in combinations(eligible, k):
                                paid, trial, final_bond = forward(stock, order, held)
                                self.assertEqual(paid.keys(), baseline.keys() - set(held))
                                self.assertEqual(len(paid) - len(baseline), -k)
                                self.assertEqual(sum(a != b for a, b in zip(final, trial, strict=True)), 2*k)
                                self.assertEqual(bond - final_bond, -k)
                                two_or_more += int(k > 1)
        self.assertGreater(two_or_more, 0)
        # Rebook the same gateway: withholding its first price-one appointment
        # allows the second booking to collect the work. The native rule is single-pass.
        order = ((0, 1), (0, 1))
        before, settled, bond = forward((0, 2), order)
        after, held_settled, held_bond = forward((0, 2), order, (0,))
        self.assertEqual((before, after), ({0: 1}, {1: 1}))
        self.assertEqual((settled, bond), (held_settled, held_bond))

    def test_direction_search_against_integer_grid(self):
        data = json.loads((m.HERE / "observations.json").read_bytes())
        grid = set(product(range(-5, 6), repeat=2)) - {(0, 0)}
        for board in m.BOARDS:
            c, rows = data[board]["births"], data[board]["meetings"]
            # Independent scoring counts all projected readings on each signature.
            def accuracy(a, b):
                buckets = {}
                for shape, sign, price, s, w, n, *_ in c:
                    scores = buckets.setdefault((shape, sign, price), {})
                    v = a*s + b*w
                    scores[v] = scores.get(v, 0) + n
                return sum(max(counts.values()) for counts in buckets.values())
            expected = max(accuracy(a, b) for a, b in grid)
            self.assertEqual(m.one_birth(c, c)["held_board_maximum_correct_after_refitting"], expected)
            score = max(sum(n for _, _, s, w, n in rows if not a*s+b*w) for a, b in grid)
            d = m.four_arm(rows, rows)["calibration_winner"]
            self.assertEqual(m.meeting_score(rows, d)["additive"], score)

    def test_positive_calibrations_and_quiet_holdout(self):
        data = json.loads((m.HERE / "observations.json").read_bytes())
        for board in m.BOARDS:
            points = {tuple(r[3:5]) for r in data[board]["births"]}
            self.assertEqual(points, {(-1, -1), (-1, 0), (0, 0), (1, 0)})
            self.assertEqual(len({2*s + b for s, b in points}), len(points))
        quiet = [row for row in data["l202"]["meetings"] if row[1] == "quiet" and any(row[2:4])]
        self.assertEqual(quiet, [["different", "quiet", -1, 0, 1], ["same", "quiet", 1, 0, 1]])
        witness = data["quiet_example"]["held_A_B_both_added_removed_bond"]
        self.assertEqual([a - r for a, r, _ in witness], [0, 0, -1])

    def test_training_tie_and_unseen_signature(self):
        c = [[1, 1, 2, 0, 0, 7], [1, 1, 2, 0, 1, 7]]
        prediction = m.fit(c, (0, 1))
        self.assertEqual(prediction, {(1, 1, 2): 0})
        held = [[*c[0][:5], 5], [2, 1, 2, 0, 0, 9]]
        self.assertEqual(m.birth_score(held, (0, 1), prediction),
                         {"correct": 5, "incorrect": 0, "unseen": 9, "total": 14})
