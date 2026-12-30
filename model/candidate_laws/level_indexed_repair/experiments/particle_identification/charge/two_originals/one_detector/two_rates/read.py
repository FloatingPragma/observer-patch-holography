"""Recover phase from Bea's payer order, then audit each native issue and refusal."""

from collections import defaultdict
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARENTS = HERE.parent
DONORS = (6, 4, 12, 34)
MODES = ("held", "caught", "refill")
TICKS = 30


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


class Replay:
    def __init__(self, panel, start):
        self.chart, self.priority = panel["chart"], panel["priority"]
        self.stock, self.hand, self.mask = (
            start[k].copy() for k in ("stock", "hand", "mask")
        )
        self.books = defaultdict(bytearray)

    def pay(self, u):
        if self.stock[u] < 2:
            return None
        side = self.hand[u]
        v = self.chart[u][side]
        bits = self.mask[u]
        self.books[u].append(8 * bits + side)
        self.books[v].append(8 * bits + 3 + self.priority[v].index(u))
        self.hand[u] = (side + 1) % 3
        self.stock[u] -= 1
        self.stock[v] += 1
        self.mask[v] |= bits
        return v

    def grant(self, u, count=1):
        self.stock[u] += count

    def paid(self, u, count=1):
        self.grant(u, count)
        for _ in range(count):
            assert self.pay(u) is not None

    def words(self):
        return {str(u): w.hex() for u, w in self.books.items() if w}


def check_cut(panel, parent):
    start = parent["opening"]
    assert panel["chart"] == start["doors"] and panel["priority"] == start["priority"]
    lab = Replay(panel, start)
    for u in (27, 9, 20, 23):
        lab.grant(u)
        while lab.stock[u] > 1:
            u = lab.pay(u)
    assert lab.words() == {k: v["words"] for k, v in parent["mount"].items()}
    u = panel["donor"]
    lab.grant(u)
    for _ in range(5):
        u = lab.pay(u)
    assert u == 5 and lab.stock[5] == 2 and lab.stock[0] == 0
    assert lab.words() == {k: v["words"] for k, v in panel["book"].items()}
    assert all(getattr(lab, k) == panel["cut"][k] for k in ("stock", "hand", "mask"))


def observe(priority, words, ticks=TICKS):
    """Bea's only input. Ordinals and co-occurrences come from one local notebook."""
    tick = 0
    frames = {0: [], 14: []}
    for entry in bytes.fromhex(words["11"]):
        code = entry % 8
        assert 3 <= code < 6
        peer = priority[11][code - 3]
        if peer == 18:
            tick += 1
        else:
            frames[peer].append(tick)
    assert tick == ticks
    return frames[0], frames[14]


def audit(panel, setup, result, periodic, ticks=TICKS):
    if periodic:
        stride, lag, mode, reset = setup
        turn = 0
    else:
        stride, gap, offset, mode, turn = setup
    lab = Replay(panel, panel["cut"])
    if mode == "caught":
        assert lab.pay(5) == 0
    lab.grant(0 if mode == "refill" else 36)
    lab.grant(18)
    lab.grant(14)
    lab.paid(14, turn + 1)
    lab.grant(36, 2 - turn)
    if periodic:
        lab.grant(0)
        affordable = lab.pay(0) is not None
        assert lab.stock[0] == 1
        if reset:
            for n in range(1, 4):
                lab.grant(0)
                if lab.pay(0) == 11:
                    break
            else:
                raise AssertionError("No reset receipt")
            lab.grant(36, 3 - n)
        else:
            lab.grant(36, 3)
    else:
        affordable = []
    for tick in range(1, ticks + 1):
        lab.paid(18, 3)
        if tick % stride == 0:
            lab.paid(14)
        else:
            lab.grant(36)
        if periodic:
            if tick - lag in range(stride, 10 * stride, stride):
                lab.paid(0)
            else:
                lab.grant(36)
        elif tick in (18 + offset, 18 + offset + gap):
            lab.grant(0)
            affordable.append(lab.pay(0) is not None)
    if mode != "caught":
        assert lab.pay(5) == 0
    assert result == [affordable, lab.words()]


def source_panels():
    old = load(PARENTS / "books.json.gz")
    return {
        (c["reverse"], c["uniform"]): c
        for c in old
        if c["guide"] is None and not c["late"]
    }


def parse(key):
    return tuple(int(p) if p.isdigit() else p for p in key.split("/"))


def first_probe(panel):
    hits = defaultdict(list)
    donor = panel["donor"]
    trials = panel["trials"]
    assert len(trials) == 36 * 3 * (3 if donor == 6 else 1)
    for key, result in trials.items():
        stride, gap, offset, mode, turn = setting = parse(key)
        signal, ref = observe(panel["priority"], result[1])
        assert len(signal) == 1 and ref[0] == 0
        assert ref[1:] == list(range((3 - turn) * stride, TICKS + 1, 3 * stride))
        if signal[0] in ref:
            hits[stride, gap, mode, turn].append(offset)
        audit(panel, setting, result, False)
    for gap, mode, turn in product((1, 2), MODES, range(3 if donor == 6 else 1)):
        phases = []
        for s in (1, 2, 3):
            (baseline,) = hits[s, gap, "held", 0]
            (observed,) = hits[s, gap, mode, turn]
            phases.append(Fraction(baseline - observed, 3 * s) % 1)
        delay = 0 if mode == "held" else -gap
        expected = Fraction(turn, 3)
        assert phases == [(expected + Fraction(delay, 3 * s)) % 1 for s in (1, 2, 3)]
        assert (2 * phases[1] - phases[0]) % 1 == expected


def steady_probe(panel, scale, strides):
    ticks = TICKS if scale == 1 else 28 * scale + 1
    readings = {}
    for key, result in panel["trials"].items():
        s, lag, mode, reset = setting = parse(key)
        signal, ref = observe(panel["priority"], result[1], ticks)
        seq = [t for t in signal if t > 0]
        assert len(seq) == 3 and seq[1] - seq[0] == seq[2] - seq[1] == 3 * s
        assert ref == [0, *range(3 * s, ticks + 1, 3 * s)]
        readings[setting] = Fraction(seq[0] - ref[1], 3 * s) % 1
        audit(panel, setting, result, True, ticks)
    assert len(readings) == 12 * len(strides)
    shifts = {}
    for s, lag, mode, reset in product(strides, (0, scale), MODES, (0, 1)):
        setting = (s, lag, mode, reset)
        shifts[setting] = (readings[setting] - readings[s, 0, "held", reset]) % 1
    return shifts


def verify():
    parents = source_panels()
    slow = {}
    for name in ("books", "periodic", "slow", "held24"):
        data = load(HERE / f"{name}.json.gz")
        assert len(data) == 16
        keys = {(p["reverse"], p["uniform"], p["donor"]) for p in data}
        assert keys == set(product((False, True), (False, True), DONORS))
        for p in data:
            key = (p["reverse"], p["uniform"], p["donor"])
            check_cut(p, parents[key[:2]])
            if name == "books":
                first_probe(p)
                continue
            scale = 1 if name == "periodic" else 12
            strides = (8,) if name == "held24" else (scale, 2 * scale, 3 * scale)
            delta = steady_probe(p, scale, strides)
            for lag, mode, reset in product((0, scale), MODES, (0, 1)):
                cell = (lag, mode, reset)
                if name == "held24":
                    expected = (2 * slow[key][12, *cell] - slow[key][24, *cell]) % 1
                    assert delta[8, *cell] == expected
                    continue
                a, b, c = (delta[s, *cell] for s in strides)
                common = (2 * b - a) % 1
                target = Fraction(-1, 3) % 1 if mode != "held" and not reset else 0
                assert common == target
                assert [a, b, c] == [
                    (target + Fraction(lag, 3 * s)) % 1 for s in strides
                ]
            if name == "slow":
                slow[key] = delta
    assert Fraction(4, 36) == Fraction(1, 9) < Fraction(1, 6)
    print(
        "Verified 2,592 single-pulse and 1,344 repeating-emitter settings, including 192 held tests."
    )
    print(
        "Caught minus held: one earlier bid interval gives zero residual across two rates."
    )
    print(
        "The emitter reads −1/3 turn. With twelve added motor marks: 0 at period 36, −1/6 at 72, −2/9 at 108."
    )
    print(
        "The unwrapped delay need not be known to predict +1/6 at period 24. Local refill reproduces the turn; a paid reset erases it."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
