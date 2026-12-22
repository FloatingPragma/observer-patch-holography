"""Two finite Duet comparisons. Guided only except the all-single release order."""

import gzip
import json
from hashlib import sha256
from math import exp
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet import candidate as d
from model.candidate_laws.duet.openwave.calorimeter.flight import apparatus
from model.candidate_laws.duet.openwave.loop import move
from model.candidate_laws.duet.quantum.instrument import event

A = (4, 7, 17, 8, 18, 9, 19, 5)
B = (4, 7, 17, 12, 13, 14, 19, 5)
C = (3, 8, 17, 7)
D = (8, 17, 12, 13)
GAMMA = (3 + 5**0.5) / 2
RECORD = Path(__file__).with_suffix(".json.gz")
PIN = "df270dd6ab9bfaa484fec1abe879b711260fe3eb235c431a5ca39579856784e6"


def steps(path):
    return zip(path, path[1:])


def minimum(s, sign):
    """A distance potential lower-bounds the cost of every residual writing."""
    distance = np.full(20, 20)
    distance[5] = 0
    for _ in range(19):
        for i, j in s.mesh.pair:
            distance[i] = min(distance[i], 1 + distance[j])
            distance[j] = min(distance[j], 1 + distance[i])
    gradient = distance @ s.divergence
    assert max(abs(gradient)) == 1 and distance[4] == 3
    assert gradient @ s.electric == -3 * sign
    assert s.electric @ s.electric >= sum(abs(s.electric)) >= 3
    return 3


def same_ray(v, w):
    assert abs(abs(np.vdot(v, w)) - 1) < 1e-12


class Run:
    """Run the unchanged law with named offers. Always retain waits."""

    def __init__(self, path, sign, extra, spare, seed):
        load = np.ones(20, int)
        load[path[0]] += sign
        load[path[-1]] -= sign
        for node, amount in extra.items():
            load[node] += amount
        s = d.ExponentialRepair(load, *apparatus()[0])
        s.hands[:] = np.eye(5)[4]
        s.reserve2.fill(6)
        for node, amount in spare.items():
            s.reserve2[node] += amount
        s.energy2 = s.total()
        s.check()
        self.s = s
        self.sign = sign
        self.seed = seed
        self.rng = np.random.default_rng(seed)
        self.history = []
        self.undo = []
        self.written = set()
        self.start = None

    def ask(self, op):
        s = self.s
        while True:
            row, answers = s.compare(op, self.rng)
            self.history.append((row, answers))
            if row["outcome"] != "waiting":
                self.written.update(np.flatnonzero(s.electric).tolist())
                return row["outcome"]

    def source(self, path):
        for a, b in steps(path):
            expect = "strict" if b == path[-1] else "odd"
            assert self.ask(move(self.s, a, b, self.sign)) == expect

    def release(self, i, recipient):
        op = d.Opportunity("face", i, self.s.face_homes[i].index(recipient))
        outcome = self.ask(op)
        assert outcome in {"released", "stable"}
        return int(outcome == "released")

    def pay(self, a, b, record=False, blank=False):
        op = event(self.s, sorted((a, b)), int(a > b), "reserve")
        if blank:
            assert op.index not in self.written
        result = self.ask(op)
        assert result in {"empty_reserve", "transferred"}
        if record:
            assert result == "transferred"
            self.undo.append(("pay", b, a))
        return int(result == "transferred")

    def route(self, path, record=False):
        for a, b in steps(path):
            assert self.pay(a, b, record)

    def carry(self, a, b, record=False):
        s = self.s
        polarity = int(s.load[a]) - 1
        assert abs(polarity) == 1 and s.load[b] == 1
        ray = s.hands[a].copy()
        assert np.linalg.norm(ray[:3]) < 1e-12
        hold, go = (move(s, x, y, polarity) for x, y in ((b, a), (a, b)))
        before = self.ledger()
        assert self.ask(hold) == "odd"
        assert self.ledger() == before
        assert self.ask(go) == "odd"
        assert s.load[b] == 1 + polarity
        same_ray(ray, s.hands[b])
        if record:
            self.undo.append(("carry", b, a))

    def ledger(self):
        return tuple(
            tuple(a.tolist()) for a in (self.s.load, self.s.reserve2, self.s.electric)
        )

    def active(self):
        return np.flatnonzero(abs(self.s.cycles.T @ self.s.electric) >= 3).tolist()

    def collect(self, a, b, number, halves, blank=False):
        """Receiver infers the yield from transfers, including failed opportunities."""
        s = self.s
        assert s.reserve2[b] == 6 and s.reserve2[a] == 6 + halves
        for who in (a, b):
            assert np.linalg.norm(s.hands[who, :3]) < 1e-12
        start = len(self.history)
        self.start = start
        for _ in range(number):
            self.pay(a, b, blank=blank)
        paid = 0
        decisions = []
        for row, answers in self.history[start:]:
            assert row["kind"] == "reserve" and set(s.mesh.pair[row["index"]]) == {a, b}
            bits = {}
            for answer in answers:
                home = answer["home"]
                bits[home] = answer["answer"] == "ready"
                price = 3 + (paid if home == b else halves - paid) / 2
                assert (
                    abs(answer["probabilities"][0] - exp((GAMMA - price) / 16)) < 1e-12
                )
            # The common success hazard is fixed throughout, including
            # attempts after the last available half.
            joint = np.prod([u["probabilities"][0] for u in answers])
            assert abs(joint - exp((2 * GAMMA - 6 - halves / 2) / 16)) < 1e-12
            if not all(bits.values()):
                assert row["outcome"] == "waiting"
                continue
            paid += int(row["outcome"] == "transferred")
            decisions.append(int(row["outcome"] == "transferred"))
        assert decisions == [1] * halves + [0] * (number - halves)
        self.stop = len(self.history)
        return "".join(map(str, decisions))

    def receipt(self, path, **results):
        """Keep every attempt with its local replies. No global time coordinate."""
        assert self.start is not None
        rows = []
        for row, answers in self.history:
            rows.append(
                [
                    row["kind"],
                    row["index"],
                    row["choice"],
                    row["outcome"],
                    [[a["home"], a["kind"], a["answer"]] for a in answers],
                ]
            )
        return dict(
            path=path,
            seed=self.seed,
            total2=self.s.total(),
            collection=[self.start, self.stop],
            reports=rows,
            **results,
        )

    def finish(self):
        s = self.s
        s.check()
        assert np.all(s.load == 1) and not self.active()
        _, adj, limit = apparatus()
        assert d.sphere._consent(s.load, np.array(adj).T, limit) == 0
        seen = [1 << i for i in range(20)]
        for _ in range(limit):
            seen = [
                u | seen[i] | seen[j] | seen[k]
                for u, (i, j, k) in zip(seen, adj, strict=True)
            ]
        assert set(seen) == {(1 << 20) - 1}


def secondary(path, sign, order, preload=True, imitate=False):
    extra = {0: -1, 4: -1, 1: 1, 6: 1} if preload else {}
    spare = {path[0]: 2, path[1]: 1, path[2]: 1, 6: 1}
    if imitate:
        spare[15] = 2
    r = Run(
        path,
        sign,
        extra,
        spare,
        [20261222, 17, int(path == D), sign + 1, order[0], int(preload), int(imitate)],
    )
    s = r.s
    if preload:
        for a, b, kind in ((1, 0, "strict"), (6, 0, "odd"), (0, 4, "strict")):
            assert r.ask(move(s, a, b, 1)) == kind
        assert (s.cycles.T @ s.electric)[[0, 11]].tolist() == [2, -2]
    else:
        # Keep the collectors' initial balances equal.
        assert r.pay(6, 0)
        assert r.pay(0, 1)
    r.source(path)
    f = 10 if path == C else 6
    assert np.all(s.load == 1) and r.active() == [f]
    assert (s.electric @ s.electric) == (6 if preload else 3)
    assert 0 not in s.face_homes[f]
    assert abs(s.cycles[:, f] @ s.electric) == 3
    if preload:
        assert (s.cycles.T @ s.electric)[[0, 11]].tolist() == [2, -2]
    assert r.release(f, 17)
    if preload:
        shift = sign if path == C else 0
        assert (s.cycles.T @ s.electric)[[0, 11]].tolist() == [2 - shift, -2 - shift]
    triggered = path == C and preload
    target = (11 if sign == 1 else 0) if triggered else None
    assert r.active() == ([target] if triggered else []), (
        path,
        sign,
        r.active(),
        s.cycles.T @ s.electric,
    )
    for i in order:
        assert r.release(i, {0: 1, 11: 6}[i]) == int(i == target)
    assert not r.active()
    assert 19 not in set().union(*(s.face_homes[i] for i in (0, 11, f)))
    for a, b, n in [(1, 5, 3), (6, 15, 2), (15, 5, 2)]:
        for _ in range(n):
            r.pay(a, b, blank=True)
    word = r.collect(5, 19, 4, 1 + 2 * (triggered or imitate), blank=True)
    r.finish()
    return r.receipt(path, secondary=target, word=word)


def extract(r, wrong):
    # Three mobile halves, all left by B. Exact ledger inverse is recorded.
    for path in ((19, 5, 1, 0, 4), (5, 1, 0), (5, 1)):
        r.route(path, True)
    r.carry(0, 4, True)
    if wrong:
        assert r.ask(move(r.s, 4, 7, r.sign)) == "insufficient_reserve"
        reverse(r)
        return
    r.carry(4, 7, True)
    r.route((4, 0), True)
    for a, b in steps(B[1:] + (1, 0)):
        r.carry(a, b, True)
    for path in (
        (13, 14, 19, 5),
        (14, 19, 5),
        (7, 4, 0),
        (17, 7, 4, 0),
        (12, 17, 7, 4, 0),
    ):
        r.route(path, True)


def reverse(r):
    for kind, a, b in reversed(r.undo):
        if kind == "pay":
            assert r.pay(a, b)
        else:
            r.carry(a, b)


def source_arm(path, sign, probe, repay, wrong=False):
    spare = {4: 7, **dict.fromkeys(path[1:-1], 1)}
    extra = {0: -sign, 6: sign} if probe else {}
    if wrong:
        assert path == B and probe and not repay
        extra = {0: sign, 6: -sign}
    r = Run(
        path,
        sign,
        extra,
        spare,
        [20261222, 38, int(path == B), sign + 1, int(probe), int(repay), int(wrong)],
    )
    s = r.s
    # A non-axial upper input checks both upper amplitudes on the traveller.
    s.hands[0, 3:] = np.array([1, 2j]) / 5**0.5
    ray = s.hands[0].copy()
    r.source(path)
    before = r.ledger()
    assert before[1] == tuple({5: 8, 19: 7}.get(i, 6) for i in range(20))
    assert s.electric @ s.electric == 7
    minimum(s, sign)
    if path == A:
        for f, payee in ((10, 4), (7, 3), (1, 1), (0, 0)):
            assert r.active() == [f] and r.release(f, payee)
        for path2 in ((4, 0), (3, 4, 0), (1, 0)):
            for _ in range(2):
                r.route(path2)
    else:
        assert not r.active()
        if probe:
            extract(r, wrong)
    gain = 8 if path == A or (probe and not wrong) else 0
    if not gain:
        assert r.ledger() == before
    assert not r.active()
    assert s.electric @ s.electric == 7 - gain // 2
    if gain:
        assert s.electric @ s.electric == minimum(s, sign)
    assert before[0] == tuple(s.load)
    same_ray(ray, s.hands[0])
    assert all(s.reserve2[i] == q + gain * (i == 0) for i, q in enumerate(before[1]))
    measured = r.ledger()
    word = r.collect(0, 6, 9, gain, blank=True)
    for _ in range(gain):
        assert r.pay(6, 0)
    assert r.ledger() == measured
    if repay:
        assert probe and path == B
        reverse(r)
        assert r.ledger() == before
        same_ray(ray, s.hands[0])
    if probe:
        assert r.ask(move(s, 0, 6, extra[0])) == "strict"
        released = not (repay or wrong)
        assert r.active() == ([5] if released else [])
        assert r.release(5, 15) == int(released)
    r.finish()
    return r.receipt(path, word=word, residual=measured[2])


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    out = []
    for sign in (-1, 1):
        for order in ((0, 11), (11, 0)):
            for path, preload, imitate in (
                (C, True, False),
                (D, True, False),
                (C, False, False),
                (D, True, True),
            ):
                out.append(secondary(path, sign, order, preload, imitate))
        for probe in (False, True):
            a = source_arm(A, sign, probe, False)
            b = source_arm(B, sign, probe, False)
            out.extend([a, b])
            assert a["total2"] == b["total2"]
            if probe:
                assert a["residual"] == b["residual"]
                out.append(source_arm(B, sign, probe, True))
                out.append(source_arm(B, sign, probe, False, wrong=True))
    return out


def verify(write=False):
    reports = run()
    raw = json.dumps(reports, separators=(",", ":"), default=int).encode()
    assert sha256(raw).hexdigest() == PIN
    if write and not RECORD.exists():
        with RECORD.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(RECORD.read_bytes()) == raw
    result = []
    for arm in reports:
        i, j = arm["collection"]
        window = arm["reports"][i:j]
        spent = [int(op[3] == "transferred") for op in window if op[3] != "waiting"]
        assert "".join(map(str, spent)) == arm["word"]
        result.append([arm["seed"], arm["word"], len(window), len(arm["reports"])])
    return result


if __name__ == "__main__":
    print(verify(sys.argv[1:] == ["--record"]))
