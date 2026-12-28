"""Execute the all-one whole-sphere opening sparsely and verify it on the public kernel."""

from collections import Counter, defaultdict
from functools import cache
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path[:0] = [str(HERE.parents[1]), str(LAW / "observer_trials"), str(LAW)]
from sphere202 import opposite_side
from screen import Screen
from opening import Opening, prepare
from engine import Settlement
from continuation import reserve, advance_reserved
from reacquire import books, snapshot

LEVEL = 202
COLLECTOR = 139
PAYER = 2 * 136
RECEIVER = 2 * 184 + 1


def sources(level):
    rng = np.random.default_rng(1)
    faces = rng.choice(20, 5, replace=False)
    fractions = rng.random(5)
    width = 4**level
    out = []
    for face, fraction in zip(faces, fractions, strict=True):
        p, q = float(fraction).as_integer_ratio()
        out.append(int(face) * width + p * width // q)
    return tuple(out)


LABELS = {2 * home: 1 << i for i, home in enumerate(sources(LEVEL))}
BEA = 2 * opposite_side(LEVEL, 0, 1)[0] + 1
PROTECTED = {0, BEA // 2, *sources(LEVEL)}


def drain(home):
    return home % 257 == 139 and home not in PROTECTED


@cache
def chart(station):
    home, lane = divmod(station, 2)
    row = []
    for side in range(3):
        v, back = opposite_side(LEVEL, home, side)
        assert opposite_side(LEVEL, v, back) == (home, side)
        row.append(2 * v + 1 - lane)
    return tuple(row)


def initial_hand(u):
    if u == PAYER:
        return chart(u).index(2 * COLLECTOR + 1)
    if u in chart(PAYER) and not drain(u // 2):
        return chart(u).index(PAYER)
    return 0


@cache
def priorities(home):
    return tuple(sorted((u for u in chart(home) if not drain(u // 2)), reverse=True))


class Sparse:
    def __init__(self):
        self.hands = {}
        self.masks = dict(LABELS)
        self.lane = 0

    def release(self, dose):
        mobile = Counter({PAYER: dose}) if dose else Counter()
        words = defaultdict(bytearray)
        collected = []
        idle = 0
        while idle < 2:
            incoming = defaultdict(list)
            moved = 0
            for u in sorted(k for k in mobile if k % 2 == self.lane):
                h = self.hands.get(u, initial_hand(u))
                for _ in range(min(mobile[u], 3)):
                    dest = chart(u)[h]
                    mask = self.masks.get(u, 0)
                    words[u].append(8 * mask + h)
                    if drain(dest // 2):
                        collected.append([u, h, dest])
                    else:
                        incoming[dest].append((u, mask))
                    mobile[u] -= 1
                    moved += 1
                    h = (h + 1) % 3
                self.hands[u] = h
                if not mobile[u]:
                    del mobile[u]
            for v, packets in incoming.items():
                for u, mask in sorted(packets, reverse=True):
                    mobile[v] += 1
                    words[v].append(8 * mask + 3 + priorities(v).index(u))
                    self.masks[v] = self.masks.get(v, 0) | mask
            assert sum(mobile.values()) + len(collected) == dose
            self.lane = 1 - self.lane
            idle = 0 if moved else idle + 1
        assert not mobile
        return dict(
            words={str(u): w.hex() for u, w in words.items()}, terminal=collected
        )


def geometry_checks():
    checked = 0
    for level in range(6):
        explicit = Screen(level)
        for h, row in enumerate(explicit.across):
            for k, v in enumerate(row):
                assert opposite_side(level, h, k) == (v, explicit.back[h, k])
                checked += 1
        assert sources(level) == tuple(
            h // 2 for h in prepare(level, placement=1, stock=1).sources
        )
    patch = prepare(202, placement=1, stock=1, seed=1499, reverse_priority=True)
    with np.load(
        LAW / "data/L202-321-equal-stock-original.npz", allow_pickle=False
    ) as f:
        raw = f["near"][:-1]
    shared = 0
    for index, row in enumerate(raw):
        for side, v in enumerate(row):
            if v < len(raw):
                assert opposite_side(202, patch.names[index], side)[0] == patch.names[v]
                shared += 1
    old = patch.names[228 // 2]
    assert old == 39 and raw[228 // 2, 1] == 139 and patch.names[139] == 38
    assert all(not drain(u // 2) for u in chart(2 * old))
    assert COLLECTOR not in PROTECTED and drain(COLLECTOR)
    assert min(chart(2 * COLLECTOR + 1)) == PAYER
    assert min(v for v in chart(PAYER) if not drain(v // 2)) == RECEIVER
    return dict(
        officialSmallSides=checked,
        sharedPhysicalPatchSides=shared,
        oldPayerTriangle=old,
        oldNeighbours=[v // 2 for v in chart(2 * old)],
        localPayerTriangle=PAYER // 2,
        neighbourTriangles=[v // 2 for v in chart(PAYER)],
        protectedSources=list(sources(LEVEL)),
        clockReporters=[0, BEA],
    )


def native_map(visited):
    # Both lanes of every visited triangle and its one-edge collar. No native
    # issue is permitted to terminate on this computational truncation.
    homes = {u // 2 for u in visited}
    homes.update(v // 2 for u in visited for v in chart(u))
    homes.update(PROTECTED)
    names = sorted(homes)
    indices = {h: i for i, h in enumerate(names)}
    sink = 2 * len(names)
    near = np.full((sink + 1, 3), sink, dtype=np.int32)
    hand = np.zeros(sink + 1, dtype=np.int32)
    stock = np.zeros(sink + 1, dtype=np.int32)
    mask = np.zeros(sink + 1, dtype=np.uint8)
    for i, h in enumerate(names):
        if drain(h):
            continue
        for lane in range(2):
            u = 2 * h + lane
            local = 2 * i + lane
            stock[local] = 1
            hand[local] = initial_hand(u)
            mask[local] = LABELS.get(u, 0)
            for k, v in enumerate(chart(u)):
                if not drain(v // 2) and v // 2 in indices:
                    near[local, k] = 2 * indices[v // 2] + v % 2
    pri = np.sort(near, axis=1)
    pri[pri == sink] = -1
    pri = np.sort(pri, axis=1)[:, ::-1].copy()
    conv = lambda u: 2 * indices[u // 2] + u % 2
    mesh = Opening(
        LEVEL,
        1,
        0,
        names,
        [conv(h) for h in LABELS],
        conv(BEA),
        near,
        sink,
        stock,
        hand,
        stock.astype(bool),
        mask,
        pri,
        None,
    )
    return mesh, conv(PAYER)


def verify_native(arms, schedules):
    visited = {int(u) for cases in arms.values() for b in cases for u in b["words"]}
    mesh, payer = native_map(visited)
    cold = Settlement(mesh).advance()
    assert not np.any(cold.credit + cold.debit)
    for name, doses in schedules.items():
        bank = reserve(cold, {payer: sum(doses)})
        for amount, expected in zip(doses, arms[name], strict=True):
            before = snapshot(bank)
            count = int(bank.stock[mesh.sink])
            advance_reserved(bank, {payer: amount})
            assert bank.settled and np.all(bank.stock[mesh.active] == 1)
            records = books(bank, before)
            words = {}
            actual = Counter()
            for site, row in records.items():
                local = int(site)
                u = 2 * mesh.names[local // 2] + local % 2
                words[str(u)] = row["words"]
                for word in bytes.fromhex(row["words"]):
                    side = word & 7
                    if side < 3 and mesh.near[local, side] == mesh.sink:
                        v = chart(u)[side]
                        assert drain(v // 2), "A working exterior was touched"
                        actual[u, side, v] += 1
            assert words == expected["words"]
            assert actual == Counter(map(tuple, expected["terminal"]))
            assert int(bank.stock[mesh.sink]) - count == amount
    return len(visited), len(mesh.names)


def former_outlet():
    full, _ = native_map({2 * 39, 2 * 38 + 1, PAYER})
    bounded = prepare(202, placement=1, stock=1, seed=1499, reverse_priority=True)
    report = {}
    for name, mesh in [("bounded", bounded), ("whole", full)]:
        payer = 2 * mesh.names.index(39)
        receiver = 2 * mesh.names.index(38) + 1
        mesh.hand[payer] = 1
        initial = Settlement(mesh).advance()
        bank = reserve(initial, {payer: 1})
        advance_reserved(bank, {payer: 1}, limit=1)
        words = bank.words(receiver).tolist() if mesh.active[receiver] else []
        assert bank.words(payer).tolist() == [1]
        collected = int(bank.stock[mesh.sink])
        if name == "bounded":
            assert not mesh.active[receiver] and collected == 1 and not words
        else:
            assert mesh.active[receiver] and collected == 0
            assert len(words) == 1 and (words[0] & 7) == 3 + priorities(
                2 * 38 + 1
            ).index(2 * 39)
            assert int(bank.stock[receiver]) == 2
        report[name] = dict(
            payerTicket=[2 * 39, 1, 1],
            payerCredit=int(bank.credit[payer]),
            receiverCredit=int(bank.credit[receiver]),
            receiverWords=words,
            terminalDebits=collected,
        )
    return report


def run():
    geometry = geometry_checks()
    schedules = {"batch": [16], "serial": [1] * 16, "single": [1], "sham": [0]}
    arms = {}
    for name, amounts in schedules.items():
        sparse = Sparse()
        arms[name] = [sparse.release(n) for n in amounts]
    touched, collar = verify_native(arms, schedules)
    return dict(
        geometry=geometry,
        formerOutletFirstPayment=former_outlet(),
        visitedWorkingStations=touched,
        verificationChartHomes=collar,
        schedules=schedules,
        arms=arms,
    )


if __name__ == "__main__":
    path = HERE / "books.json.gz"
    value = run()
    if sys.argv[1:] == ["--write"]:
        path.write_bytes(
            gzip.compress(json.dumps(value, sort_keys=True).encode(), mtime=0)
        )
    else:
        assert json.loads(gzip.decompress(path.read_bytes())) == value
    print(
        "Verified whole Level 202 finite support, terminal contacts and native notebook words."
    )
