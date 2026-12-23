"""Two probes of one prepared source, with one reference in the same release."""

from fractions import Fraction as Q
from itertools import combinations
import json
from math import prod
import sys

import numpy as np

from ..hinge import law
from ..hinge.packet_clock.field import unfold
from ..hinge.packet_clock.propagation import distance
from ..hinge.screen import Screen
from ..hinge.three_regions import rotation
from .beam_reader import MIRROR, matchings, panel, tomography, validate
from .replay import digest, execute, independent, toggle

PATH = (196, 240, 243, 241, 252, 246, 247, 244, 232, 644, 647, 645, 653, 650)
OTHER = (713, 406, 407, 405, 438, 444, 447, 446, 441, 394, 395, 393, 454, 460)
D = 13
STOP = 18
SEED = 14130200


def lane(s, a, b):
    (k,) = np.flatnonzero(s.across[a] == b)
    return int(k)


class Bench:
    def __init__(self, path=PATH, extra=None):
        self.path = path
        s = self.s = Screen(3)
        home, perm = rotation(s)
        self.rays = [np.array(path), home[list(path)], home[home[list(path)]]]
        self.slots = np.array(
            [np.arange(3 * s.n_homes).reshape(-1, 3), perm, perm.ravel()[perm]]
        )
        assert np.unique(self.rays).size == 3 * len(path)
        a, b = path[0], path[-1]
        da, db = distance(s, a), distance(s, b)
        assert set(np.flatnonzero(da + db == D)) == set(path) and da[b] == D
        self.region = set(np.flatnonzero(da + db <= STOP))
        assert self.region.issubset(unfold(s, path[6], 9))
        # Neither the opposite emitter nor either contrast can reach a wrong
        # receiver before the end of the reading.
        assert (
            min(
                da[home[a]],
                da[home[home[b]]],
                da[home[home[a]]],
                db[home[home[b]]],
                db[home[b]],
                db[home[a]],
            )
            > STOP
        )
        assert not self.region.intersection(np.ravel(self.rays[1:]))
        self.extra = []
        if extra is not None:
            a, b = extra
            for _ in range(3):
                assert a not in self.rays[0] and b not in self.rays[0]
                self.extra.append((a, lane(s, a, b)))
                a, b = home[a], home[b]
        self.changes = [
            (h, lane(s, h, j))
            for ray in self.rays
            for h, j in zip(ray[1:-1:2], ray[2::2], strict=True)
        ]

    def prepare(self, first):
        base = -np.sign(first).astype(np.int8).ravel()
        return np.prod(base[self.slots], axis=0, dtype=np.int8)

    def opening(self, base, mask, emit):
        op = base
        for i, (h, k) in enumerate(self.changes):
            if i % 6 in mask:
                op = toggle(self.s, op, h, [k])
        for h, k in self.extra:
            op = toggle(self.s, op, h, [k])
        if emit:
            for h in (self.rays[0][0], self.rays[1][-1]):
                op = toggle(self.s, op, h, range(3))
        return op

    def calibrate(self, first, control):
        outgoing = first[self.s.across, self.s.back]
        assert np.all(abs(outgoing) == abs(outgoing[:, :1]))
        mag = abs(outgoing[:, 0])
        counts = mag if control else 6 - mag
        assert set(counts) == {3, 4}
        assert sum(counts == 4) == 18 + 2 * len(self.extra)
        for h, k in self.extra:
            assert counts[h] == counts[self.s.across[h, k]] == 4
        masks = []
        for ray in self.rays:
            assert counts[ray[0]] == counts[ray[-1]] == 3
            q = counts[ray[1:-1]].reshape(6, 2)
            assert np.array_equal(q[:, 0], q[:, 1])
            masks.append(tuple(np.flatnonzero(q[:, 0] == 4).tolist()))
        assert masks[0] == masks[1] == masks[2] and len(masks[0]) == 3
        signs = -np.sign(first.ravel()[self.slots[2]]).astype(int)
        return masks[0], signs, counts

    def read(self, book, control, emit):
        mask, signs, counts = self.calibrate(book[0], control)
        q = np.full_like(counts, 3) if control else counts
        flat = book.reshape(len(book), -1)
        data = []
        sample = []
        for arm, route in enumerate((self.path, self.path[::-1])):
            h = route[-1]
            # Withhold the later books when predicting all three signed lanes.
            predicted = forecast(self.s, self.region, route, signs, q)
            ref = flat[:, self.slots[2, h]]
            observed = (ref - flat[:, self.slots[arm, h]]) / 6
            assert np.array_equal(
                observed, predicted if emit else np.zeros_like(observed)
            )
            if not emit:
                continue
            assert not observed[: D - 1].any()
            direct = lane(self.s, h, route[-2])
            prompt = observed[D - 1, direct]
            phase = prod(
                int(signs[a, lane(self.s, a, b)]) for a, b in zip(route, route[1:])
            )
            assert prompt == phase * Q(2, 3) ** (D - 1) * (
                1 if control else Q(3, 4) ** 6
            )
            sample.append((observed[D - 1, direct], observed[D + 3, direct]))
            data.append(
                observed[D - 1 :, [direct, (direct + 1) % 3, (direct + 2) % 3]] / prompt
            )
        if emit:
            assert np.array_equal(data[0].sum(axis=1), data[1].sum(axis=1))
        return mask, np.array(data, dtype=object), sample


def forecast(s, region, route, signs, q):
    """Propagate only a unit contrast from measured signs and local transfer taps."""
    start, end = route[0], route[-1]
    incoming = {h: [Q(0)] * 3 for h in region}
    incoming[start] = [Q(1)] * 3
    links = {
        h: [(k, j, s.back[h, k]) for k, j in enumerate(s.across[h]) if j in region]
        for h in region
    }
    past = {h: [] for h in region}
    result = []
    for _ in range(STOP):
        nxt = {h: [Q(0)] * 3 for h in region}
        for h, x in incoming.items():
            r = int(q[h]) - 3
            p = Q(2, 3 + r)
            u = p * sum(x)
            if r:
                u += (
                    p
                    * p
                    * r
                    * sum(a * (p * r - 1) ** j for j, a in enumerate(reversed(past[h])))
                )
                past[h].append(sum(x))
            for k, j, i in links[h]:
                nxt[j][i] = int(signs[h, k]) * (u - x[k])
        result.append(nxt[end])
        incoming = nxt
    return np.array(result, dtype=object)


def compare(records, pairs):
    weights = panel(pairs)

    def mean(read):
        return sum(w * read(records[k]) for k, w in weights.items()) / 8

    total = mean(lambda x: x[0].sum(axis=1))
    sides = mean(lambda x: x[:, 2, 1:].sum(axis=1))
    assert tuple(total[:2]) == (0, 0)
    return [str(total[2]), *map(str, sides), *map(str, total[3:])]


def survey(bench, control, seed, trial=None, *, choices=None):
    s = bench.s

    def run(op, index, length):
        shuffle = seed + index if seed == SEED + 1 else None
        book = execute(s, op, control=control, shuffle=shuffle, length=length)
        if control:
            signs, _, counts = law.settle(s, op)
            x = law.start(s, counts.astype(object))
            for t, row in enumerate(book, 1):
                x = law.step(s, signs, x)
                assert np.array_equal(x, row * 3**t)
        else:
            independent(s, op, 0, None, book)
        return book

    pilot = run(law.opening(s, seed), 0, 1)
    base = bench.prepare(pilot[0])
    records = {}
    hashes = {}
    if choices is None:
        choices = (
            list(combinations(range(6), 3)) if seed != SEED + 1 else list(panel(MIRROR))
        )
    for i, mask in enumerate(choices, 1):
        book = run(bench.opening(base, mask, True), i, STOP)
        got, response, samples = bench.read(book, control, True)
        if trial is not None:
            trial.append((samples, response, got))
        assert got == mask
        records[got] = response
        hashes["".join(map(str, mask))] = digest(book)
    blank = run(bench.opening(base, choices[0], False), 99, STOP)
    assert bench.read(blank, control, False)[0] == choices[0]
    return records, dict(pilot=digest(pilot), blank=digest(blank), releases=hashes)


def collect(control=False):
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    bench = Bench()
    records, primary = survey(bench, control, SEED)
    check, confirm = survey(bench, control, SEED + 1)
    for k, data in check.items():
        assert np.array_equal(records[k], data)
    assert all(x[0, 1].sum() == (0 if control else 3) for x in records.values())
    if control:
        assert all(np.array_equal(x, records[(0, 1, 2)]) for x in records.values())
    trial = []
    _, second = survey(Bench(OTHER), control, SEED + 2, trial)
    return dict(
        transfer=second,
        blind=validate(records, trial),
        information=tomography(records),
        law="hinge" if control else "hinge_return",
        primary=primary,
        confirm=confirm,
        contrasts={p: compare(records, p) for p in matchings()},
        readings={
            "".join(map(str, k)): [str(x) for x in v[0].sum(axis=1)]
            for k, v in records.items()
        },
    )


if __name__ == "__main__":
    print(json.dumps(collect(control="--hinge" in sys.argv), indent=2))
