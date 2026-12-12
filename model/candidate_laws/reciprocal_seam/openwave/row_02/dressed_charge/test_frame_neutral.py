"""Audit address routing, signs and custody on the physical neutral word bank."""

from fractions import Fraction
from itertools import product
from math import factorial
import unittest

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    frame_arms as arms, frame_neutral as n,
)


def parity(values):
    return (-1)**sum(x > y for i, x in enumerate(values) for y in values[i+1:])


def replay(swaps, labels=n.ORDER+(0, 0)):
    sites = n.layout()[0]
    word = {a: (4 if v & (1 << b) else 0)
            for owners, v in zip(sites, labels, strict=True) for b, a in enumerate(owners)}
    flux = n.blank()[1].copy()
    for pair in swaps:
        if pair and arms.book(word, flux, *pair):
            raise AssertionError("Nonzero electric work")
    return n.read(word)


class NeutralWordTest(unittest.TestCase):
    def test_attachment(self):
        word, flux = n.blank()
        old, cuts = arms.blank()
        self.assertFalse(word.keys() & old.keys())
        self.assertEqual(len(word), 160)
        self.assertEqual(len(flux), 160)
        self.assertEqual(set(flux.values()), {0})
        self.assertEqual(list(word.values()).count(4), 75)
        self.assertEqual(n.read(word), n.ORDER+(0, 0))
        w = arms.source.fixed.archive()
        with np.load(arms.source.fixed.fork.JOURNAL, allow_pickle=False) as journal:
            e = journal["electric"]
        connected = set(old)
        for i, j in flux:
            self.assertNotEqual(i in connected, j in connected)
            connected.update((i, j))
            for a, b in ((i, j), (j, i)):
                k, = np.flatnonzero(w["peers"][a] == b)
                self.assertTrue(w["enrolled"][a, k])
                self.assertEqual(e[a, k], 0)
        self.assertEqual(connected, word.keys() | old.keys())
        incident = {tuple(sorted((i, j))) for i in connected for j in arms.graph()[i]}
        self.assertEqual(set(n.closed()), incident-cuts.keys()-flux.keys())

    def test_every_physical_transposition(self):
        sites, _ = n.layout()
        for i, j in product(range(32), repeat=2):
            steps = n.exchange(i, j)
            self.assertEqual(len(steps), 335)
            # Label every bit separately, including equal-valued bits on the wire.
            at = {x: x for x in n.blank()[0]}
            for pair in steps:
                if pair:
                    a, b = pair
                    at[a], at[b] = at[b], at[a]
            expected = list(sites)
            expected[i], expected[j] = expected[j], expected[i]
            self.assertEqual([tuple(at[x] for x in slot) for slot in sites], expected)
            target = list(n.ORDER+(0, 0))
            target[i], target[j] = target[j], target[i]
            self.assertEqual(replay(steps), tuple(target))

    def test_shuffle_sign_and_reversible_erasure(self):
        rng = np.random.default_rng(30103011)
        # Each possible digit at each stage, followed by mixed-control paths.
        controls = [tuple(j if i == stop else i for i in n.STAGES)
                    for stop in n.STAGES for j in range(stop+1)]
        samples = [tuple(int(rng.integers(i+1)) for i in n.STAGES) for _ in range(10)]
        for digits in controls+samples:
            labels = list(n.ORDER)
            for i, j in zip(n.STAGES, digits, strict=True):
                labels[i], labels[j] = labels[j], labels[i]
            self.assertEqual(n.choices(labels), digits)
            self.assertEqual(n.uncompute(digits, labels), (0,)*29)
            offset = tuple((d+1) % (i+1) for i, d in zip(n.STAGES, digits))
            self.assertEqual(n.uncompute(offset, labels), (1,)*29)
            path = n.shuffle(digits)
            self.assertEqual(path["steps"], 9715)
            self.assertEqual(path["sign"], parity(labels))
            if digits in samples:
                control = n.shuffle(digits, alternating=False)
                self.assertEqual(control["sign"], 1)
                self.assertEqual(control["swaps"], path["swaps"])
                self.assertEqual(replay(path["swaps"]), tuple(labels)+(0, 0))
                permutation = [labels.index(i) for i in n.ORDER]
                self.assertEqual(n.transfer(permutation)["swaps"], path["swaps"])
        # Uniform projection from each controlled shuffle stage.
        probability = Fraction(1)
        for i in n.STAGES:
            probability *= Fraction(i+1, (i+1)**2)
        self.assertEqual(probability, Fraction(1, factorial(30)))

    def test_ordered_custody_and_repetition(self):
        for k in (0, 1, 2):
            for h in product(range(30), repeat=k):
                steps = n.extract(h)
                self.assertEqual(steps["steps"], k*335)
                branch = n.branch(h)
                symmetric = n.branch(h, alternating=False)
                self.assertEqual(symmetric.probability, branch.probability)
                if len(set(h)) != k:
                    self.assertEqual(replay(steps["swaps"])[-1], 0)
                    self.assertEqual((branch.probability, branch.sign, symmetric.sign), (0, 0, 0))
                    continue
                target = list(range(k+1, 31))
                for slot, value in sorted(zip(h, range(1, k+1))):
                    target.insert(slot, value)
                out = replay(steps["swaps"], tuple(target)+(0, 0))
                self.assertEqual(branch.probability, Fraction(factorial(30-k), factorial(30)))
                self.assertEqual((branch.sign, symmetric.sign), (parity(target), 1))
                self.assertEqual(branch.custody, out[30:])
                self.assertEqual(tuple(i for i, v in enumerate(out[:30]) if v), branch.slots)
                self.assertEqual(tuple(out[i] for i in branch.slots), branch.labels)
        for labels in ((29, 1), (12, 16)):
            h = (4, 2)
            result = n.branch(h, labels)
            before = list(result.labels)
            before.insert(2, labels[1])
            before.insert(4, labels[0])
            self.assertEqual(result.sign, parity(before))
            self.assertEqual(replay(n.extract(h)["swaps"], tuple(before)+(0, 0))[-2:], labels)

    def test_complement_phase_on_enrolled_turns(self):
        junction = ((1, 2), (2, 26), (3, 2), (2, 1), (26, 2), (2, 3))
        for i, j in junction:
            self.assertIn(tuple(sorted((i, j))), arms.contacts())
        for h in ((), (1,), (1, 3), (2, 26), (1, 2)):
            initial = n.branch(h)
            labels = dict(zip(initial.slots, initial.labels))
            before = tuple(labels.get(i, 0) for i in range(30))+initial.custody
            at = list(range(30))
            out = before
            for i, j in junction:
                at[i], at[j] = at[j], at[i]
                out = replay(n.exchange(i, j), out)
                ordered = tuple(at.index(slot) for slot in h)
                final = n.branch(sorted(ordered))
                self.assertEqual([i for i in range(30) if not out[i]], sorted(ordered))
                self.assertEqual(out[-2:], initial.custody)
                effect = initial.sign*parity([out[i] for i in final.slots])*final.sign
                self.assertEqual(effect, parity(at)*parity(ordered))
            destination = [at.index(i) for i in range(30)]
            self.assertEqual(out, replay(n.transfer(destination)["swaps"], before))
            if h == (1, 3):
                self.assertEqual(effect, -1)
                self.assertEqual(replay(n.exchange(1, 3), before), before)


if __name__ == "__main__":
    unittest.main()
