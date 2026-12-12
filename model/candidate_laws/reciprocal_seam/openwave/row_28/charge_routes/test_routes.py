"""Independent decoder, timing controls and arithmetic checks."""

from collections import Counter, deque
from functools import reduce
from itertools import product
import json
from math import factorial, log
from operator import mul
import unittest

from model.candidate_laws.reciprocal_seam.openwave.row_28.charge_routes import (
    access,
    estimate,
    measure as m,
)


def decode_from_pair(line):
    """A nonzero difference fixes its own ordered pair, no pilot or census."""
    for j, y in enumerate(line):
        d = y - line[0]
        if d:
            origin = {1: 0, 3: -3, 4: -3, -1: 1, -3: 0, -4: 1}[d]
            return [origin + x - line[0] for x in line]
    return None


class Routes(unittest.TestCase):
    def test_exact_alphabet(self):
        for length in range(1, 8):
            seen = Counter()
            for word in product([-3, 0, 1], repeat=length):
                inventory = tuple(sorted(word))
                # Original single receiver at position 0.
                line = tuple(x - word[0] for x in word)
                self.assertIn(list(word), m.decode(line))
                seen[inventory, line] += 1
                if len(set(word)) > 1:
                    self.assertEqual([list(word)], m.decode(line))
                    self.assertEqual(list(word), decode_from_pair(line))
                else:
                    self.assertEqual(3, len(m.decode(line)))
            self.assertEqual(max(seen.values()), 1)
            self.assertEqual(len({line for _, line in seen}), 3**length - 2)
            for inv, count in Counter(key[0] for key in seen).items():
                self.assertEqual(count, m.capacity(inv))

    def test_direct_receiver(self):
        record = json.loads(m.SCAN.read_text())
        for name, data in record["comparison"].items():
            rows = (
                m.deposited()
                if name == "level202_panel"
                else m.small(int(name[-1]), None)
            )
            sites = data["original_singles"]
            word = [rows[i][2][6] for i in sites]
            counts = Counter(word)
            size = factorial(len(word)) // reduce(mul, map(factorial, counts.values()))
            self.assertEqual(int(data["messages"]), size)
            self.assertAlmostEqual(data["nats_per_region_owner"], log(size) / len(rows))
            for reader in data["readers"]:
                # Use unweighted distances from outward signs, independently
                # of the replay's BFS route construction and swap histories.
                todo = deque([reader])
                dist = {reader: 0}
                while todo:
                    i = todo.popleft()
                    for v, edge in zip(rows[i][1], rows[i][2][:3], strict=True):
                        if v in rows and v not in dist and edge != -128:
                            dist[v] = dist[i] + 1
                            todo.append(v)
                self.assertEqual(sorted(u for u in dist if rows[u][0] == 1), sites)
                for stage, want in [
                    ("original", word),
                    ("rotated", word[-1:] + word[:-1]),
                ]:
                    r = data["scans"][stage][str(reader)]
                    self.assertEqual(r["exchanges"], 2 * sum(dist[i] for i in sites))
                    self.assertEqual(r["max_one_way"], max(dist[i] for i in sites))
                    line = r["outward_changes"]
                    self.assertEqual(want, decode_from_pair(line))
                    home = (
                        want[sites.index(reader)]
                        if reader in sites
                        else rows[reader][2][6]
                    )
                    self.assertEqual(line, [x - home for x in want])
            self.assertNotEqual(word, word[-1:] + word[:-1])
            before = data["scans"]["original"]
            after = data["scans"]["rotated"]
            self.assertNotEqual(before, after)

    def test_blind_hidden_and_disconnected_controls(self):
        # Two assignments become exactly confusable if a hidden cycle can intervene.
        symbols = [1, 4, 5]
        field = {(0, 1): 0, (1, 0): 0, (1, 2): 0, (2, 1): 0}
        g = {0: [1], 1: [0, 2], 2: [1], 3: []}
        paths = m.routes(g, 0)
        self.assertNotIn(3, paths)
        labels = dict(enumerate(symbols))
        source = labels.copy()
        m.rotate(labels, field, paths, [0, 1, 2])
        self.assertNotEqual(source, labels)
        first = m.scan(labels, field, paths, [0, 1, 2])
        second = m.scan({0: 5, 1: 1, 2: 4}, {k: 0 for k in field}, paths, [0, 1, 2])
        self.assertEqual(first, second)
        for label in [1, 4, 5]:
            # Last hop measured only after its inverse.
            pair = {0: 4, 1: label}
            seam = {(0, 1): 17, (1, 0): -17}
            for _ in range(2):
                m.apply(pair, seam, 0, 1)
            self.assertEqual(seam[0, 1], 17)

    def test_prefix(self):
        for length in range(1, 8):
            for r in range(length + 1):
                words = {}
                for word in product(range(3), repeat=length):
                    limits = tuple(word.count(i) for i in range(3))
                    words.setdefault(limits, set()).add(word[:r])
                for limits, prefixes in words.items():
                    self.assertEqual(access.count(r, limits), len(prefixes))
        self.assertEqual(
            access.result(), json.loads((m.HERE / "access.json").read_text())
        )

    def test_replay(self):
        self.assertEqual(m.run(), json.loads(m.SCAN.read_text()))

    def test_sphere_bounds(self):
        r = json.loads((m.HERE / "bounds.json").read_text())
        self.assertEqual(estimate.proof(), r["preparation"])
        self.assertEqual(estimate.sky(), r["geometry"])
        self.assertGreater(
            m.run()["observed_origins"], r["preparation"]["maximum_local_disk_owners"]
        )
        self.assertGreater(
            r["preparation"]["log_alphabet_lower_per_owner"], 1.6309682414 / 4
        )


if __name__ == "__main__":
    unittest.main()
