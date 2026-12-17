"""Finite checks behind the axiom and theorem rows of the scorecard."""

import argparse
import json
import random
from collections import Counter, deque
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.experiments.interval_echo_consensus.public_event_grammar import grammar

from ..reciprocal_seam import engine
from ..reciprocal_seam_v4 import delivery
from ..reciprocal_seam_v4.cell import port_service
from ..reciprocal_seam_v4.dynamics import Sector
from . import detector, dynamics, sharp, spheres
from .checks import close
from .runner import verify

HERE = Path(__file__).resolve().parent
LEVELS = (1, 2, 3, 4)
CLICKS = HERE / "clicks.json"
TRIALS = json.loads((detector.RUNS.parent / "coupled/table-contract.json").read_bytes())
# Detectors between the triplet and the doublet, and the ten that read one block.
CROSS = [i for i, s in enumerate(TRIALS["analyzers"]) if s[:2] in "03 04 13 14 23 24"]
BLOCK = [i for i in range(22) if i not in CROSS]


def accepted(board):
    """Gateways enrolled at both ends."""
    g, back, offer = board["neighbors"], board["reverse"], board["primary_rows"][:, 7]
    return (((offer[:, None] >> np.arange(3)) & (offer[g] >> back)) & 1).astype(bool)


# Consensus.lean


def table(peers, home):
    """The home journal written as in the proof, one version after another."""
    held = [{i: (x, 0, None)} for i, x in enumerate(home)]
    version = 0
    while True:
        version += 1
        after = [dict(row) for row in held]
        for i, row in enumerate(after):
            for k in peers[i]:
                for origin, (reading, _, _) in held[k].items():
                    row.setdefault(origin, (reading, version, k))
        if after == held:
            return held
        held = after


def journals(level):
    board = spheres.preparation(level)
    g = board["neighbors"]
    ports, loads = engine.native_inputs(g, board["reverse"], board["primary_rows"])
    expected = table([[k for _, k in row] for row in ports], loads)

    def same(owner, distance, slot):
        known = np.flatnonzero(distance != engine.UNREACHABLE).tolist()
        assert expected[owner] == {
            o: (loads[o], int(distance[o]), None if o == owner else int(g[owner, slot[o]]))
            for o in known
        }

    runs = [engine.simulate(ports, loads, on_owner=same)]
    runs += [engine.simulate(ports, loads, schedule=s) for s in ("descending", 1, 2)]
    (digest,) = {r["journal_sha256"] for r in runs}
    assert digest == spheres.PINS["levels"][str(level)]["journal"]
    return {"level": level, "orders": len(runs), "components": runs[0]["component_sizes"]}


def settle(word, contacts, seed, rng):
    """One pass. The next contact is any whose ends have written every earlier one."""
    word = list(word)
    queue = [deque() for _ in word]
    for k, ends in enumerate(contacts):
        for i in ends:
            queue[i].append(k)
    ready = [k for k, (i, j) in enumerate(contacts) if queue[i][0] == queue[j][0] == k]
    receipts = {}
    while ready:
        k = ready.pop(rng.randrange(len(ready)))
        i, j = contacts[k]
        receipts[k] = t = sharp.draw(word[i], word[j], 0, i, j, seed, 0)
        word[i], word[j] = t.left, t.right
        for x in (i, j):
            queue[x].popleft()
        for n in {queue[x][0] for x in (i, j) if queue[x]}:
            a, b = contacts[n]
            if queue[a][0] == queue[b][0] == n:
                ready.append(n)
    assert len(receipts) == len(contacts)
    return word, receipts


def orders(level, trials=8):
    """Every legal order of the pass leaves the archived stocks."""
    board = spheres.preparation(level)
    rows, visits, electric, _ = spheres.sharp_pass(board)
    contacts = spheres.measured(board, rows, visits, electric)[2]
    seed = spheres.source.SEED
    runs = [settle(visits[:, 0].tolist(), contacts, seed, random.Random(n)) for n in range(trials)]
    assert all(r == runs[0] for r in runs) and runs[0][0] == visits[:, 1].tolist()
    return {"level": level, "contacts": len(contacts), "orders": trials}


# A1 and A2


def corners(g, back):
    """Corner s of a home lies between gateways s and s + 1. Homes around it form a ring."""
    ring = np.full(g.shape, -1)
    count = 0
    for i, s in np.ndindex(g.shape):
        if ring[i, s] < 0:
            a, b = i, s
            while ring[a, b] < 0:
                ring[a, b] = count
                b = (b + 1) % 3
                a, b = int(g[a, b]), int(back[a, b])
            count += 1
    return ring, count


def support(level):
    """The rings of homes cover one oriented sphere and refine the next coarser one."""
    board = spheres.preparation(level)
    ring, count = corners(board["neighbors"], board["reverse"])
    homes = len(ring)
    assert count - 3 * homes // 2 + homes == 2
    result = {"level": level, "rings": dict(Counter(np.bincount(ring.ravel()).tolist()))}
    if level > 1:
        coarse = spheres.preparation(level - 1)
        above, size = corners(coarse["neighbors"], coarse["reverse"])
        shared = [None] * count
        for i, row in enumerate(ring):
            for r in row:
                here = set(above[i // 4].tolist())
                shared[r] = here if shared[r] is None else shared[r] & here
        # A ring keeps its own corner, or sits on a seam and takes one end of it.
        assert Counter(map(len, shared)) == {1: size, 2: count - size}
        image = np.array([max(x) for x in shared])[ring]
        turn = {tuple(np.roll(row, n)): i for i, row in enumerate(above) for n in range(3)}
        degree = Counter()
        for row in image.tolist():
            if len(set(row)) == 3:
                degree[turn.get(tuple(row), -1)] += 1
        assert degree == {i: 1 for i in range(len(above))}
        result["degree"] = 1
    return result


@cache
def lifts():
    """The sixty registered pulse words on the stock, with the signs of their products."""
    tab = detector.table()
    maps = tab["permutation"][::2].astype(int)
    u = np.array([np.asarray(c, complex) for c in delivery.operator_state_tables()[0]])[::2]
    h = np.array(port_service())
    weak = np.diag([1, 1, 1, -1, -1])
    sign = np.zeros((60, 60), int)
    for a in range(60):
        close(u[a] @ h @ u[a].conj().T, h[maps[a]])
        for b in range(60):
            word, target = u[a] @ u[b], u[tab["product"][a, b]]
            sign[a, b] = not np.allclose(word, target, atol=1e-9)
            close(word, weak @ target if sign[a, b] else target)
    return tab["product"].astype(int), tab["inverse"].astype(int), sign


def loops(level):
    """Walk closed routes of accepted contacts and carry the pointed chart along."""
    product_, inverse, sign = lifts()
    unit = int(np.flatnonzero((product_ == np.arange(60)).all(axis=1))[0])

    def after(x, y):
        return int(product_[x[0], y[0]]), (x[1] + y[1] + int(sign[x[0], y[0]])) % 2

    def back(x):
        n = int(inverse[x[0]])
        return n, (x[1] + int(sign[x[0], n])) % 2

    board = spheres.preparation(level)
    g, reverse, mouths = (board[k] for k in ("neighbors", "reverse", "mouths"))
    frame = detector.table()["frame"]
    triple = np.sort(mouths, axis=1)
    step = {}
    for i, s in np.argwhere(accepted(board)).tolist():
        j, t = int(g[i, s]), int(reverse[i, s])
        if i < j:
            a, b = (int(frame[(*triple[x], mouths[x, y])]) for x, y in ((i, s), (j, t)))
            step[i, j] = int(product_[inverse[b], a]), 0
            step[j, i] = back(step[i, j])
    near = {}
    for i, j in step:
        near.setdefault(i, []).append(j)
    start = 0
    carried, tree, todo = {start: (unit, 0)}, set(), deque([start])
    while todo:
        i = todo.popleft()
        for j in near[i]:
            if j not in carried:
                carried[j] = after(step[i, j], carried[i])
                tree |= {(i, j), (j, i)}
                todo.append(j)
    closed = [
        after(back(carried[j]), after(x, carried[i]))
        for (i, j), x in step.items()
        if i < j and i in carried and (i, j) not in tree
    ]
    group, todo = {(unit, 0)}, deque([(unit, 0)])
    while todo:
        x = todo.popleft()
        for y in {after(c, x) for c in closed} - group:
            group.add(y)
            todo.append(y)
    return {
        "level": level,
        "homes": len(carried),
        "loops": len(closed),
        "unturned_with_sign": sum(x == (unit, 1) for x in closed),
        "rotations": len({x for x, _ in group}),
        "lifts": len(group),
    }


# A3


def least_informed():
    """Given both reports, spread evenly over the balanced pairs of the same total."""
    for a, b in dynamics.STOCKS:
        total = dynamics.LOADS[a] + dynamics.LOADS[b]
        pairs = [(x, total - x) for x in range(3) if 0 <= total - x <= 2]
        cost = min(x * x + y * y for x, y in pairs)
        open_ = [p for p in pairs if p[0] ** 2 + p[1] ** 2 == cost]
        for field in range(-6, 7):
            found = Counter()
            for t in dynamics.write(a, b, field):
                found[dynamics.LOADS[t.left], dynamics.LOADS[t.right]] += abs(t.amplitude) ** 2
            assert set(found) == set(open_)
            close([found[p] for p in open_], 1 / len(open_))
    return {"inputs": len(dynamics.STOCKS), "fields": 13}


# Free evolution and public probabilities


def flow():
    """One generator per matched contact. Its unit step is the registered release."""
    worst = 0
    for a, b, e in product(range(6), range(6), range(-3, 4)):
        s = Sector(((0, 1),), {0: a, 1: b}, (e,))
        h = s.hamiltonian
        assert np.array_equal(h, h.T)
        close(expm(-0.3j * h) @ expm(-0.7j * h), expm(-1j * h))
        step = dynamics.release({((a, b), (e,), ()): 1}, [(0, 1)], 1)
        got = [step[w, f, ()] for w, f in zip(s.words, s.fluxes, strict=True)]
        worst = max(worst, abs(got - expm(-1j * h)[:, 0]).max())
    assert worst < 1e-12
    return {"inputs": 6 * 6 * 7}


def contact(far=False):
    """The complete write and one free step on 49 stocks, as either end computes them."""
    place = {w: n for n, w in enumerate(dynamics.STOCKS)}
    arms, free = {}, np.eye(49, dtype=complex)
    for (a, b), n in place.items():
        # The field outside the left home is zero, so its charge fixes the link.
        field = dynamics.Q[a]
        for t in dynamics.write(b, a, -field) if far else dynamics.write(a, b, field):
            out = (t.right, t.left) if far else (t.left, t.right)
            assert t.flux == (-1 if far else 1) * dynamics.Q[out[0]]
            key = dynamics.LOADS[a], dynamics.LOADS[b], t.collar
            arms.setdefault(key, np.zeros((49, 49), complex))[place[out], n] += t.amplitude
        if max(a, b) < 6:
            free[:, n] = 0
            for (w, _, _), z in dynamics.release({((a, b), (field,), ()): 1}, [(0, 1)], 1).items():
                free[place[w], n] += z
    return arms, free


def events():
    """Compile histories of one contact. Equal public readings have equal effects."""

    def program(end, n, again):
        """n free steps and the paired report. Unequal loads can call a second report."""
        arms, free = contact(end)
        more = grammar.unitary("free", free, program(end, 0, False)) if again else None
        step = grammar.Step(
            "report",
            tuple((k, m, more if again and k[0] != k[1] else grammar.Halt()) for k, m in arms.items()),
        )
        for _ in range(n):
            step = grammar.unitary("free", free, step)
        return step

    seed = np.random.default_rng(5).normal(size=(2, 49, 49))
    rho = (seed[0] + 1j * seed[1]) @ (seed[0] + 1j * seed[1]).conj().T
    rho /= np.trace(rho).real
    histories = 0
    for n in range(3):
        runs = [
            grammar.compile_program(program(*c), 49)
            for c in product((False, True), (n,), (False, True))
        ]
        laws = [grammar.runtime_law(r, rho) for r in runs]
        histories += sum(map(len, runs))
        for loads in product(range(3), repeat=2):

            def shown(h, n=n, loads=loads):
                return h[n][:2] == loads

            effects = [grammar.event_effect(r, shown) for r in runs]
            close(effects[1:], effects[:1] * 3)
            weight = np.trace(rho @ effects[0]).real
            close([sum(p for h, p in q.items() if shown(h)) for q in laws], weight)
            if n == 1 and loads == (1, 0):
                # A neutral upper beside a vacancy. One free step makes the report read phase.
                pair = [dynamics.STOCKS.index(w) for w in ((4, 0), (0, 4))]
                close(effects[0][np.ix_(pair, pair)], [[0.5, 0.5j], [-0.5j, 0.5]])
    return {"histories": histories}


# Twelve currents in the recorded trials


def tally(folder):
    """Read the booked trials of one archived cut, in the sender's own chart."""
    folder = Path(folder)
    pins = json.loads((folder / "manifest.json").read_bytes())["files"]
    key = {tuple(map(tuple, t)): n for n, t in enumerate(TRIALS["trials"])}
    home = np.zeros((120, 157), int)
    for c, row in enumerate(detector.table()["permutation"].astype(int)):
        sent = np.argsort(row)
        for n, t in enumerate(TRIALS["trials"]):
            home[c, n] = key[tuple((int(sent[p]), s) for p, s in t)]
    stock, pair = np.zeros((2, 157 * 24)), np.zeros((2, 157 * 18))
    mask = folder / "material/core-mask.u8"
    core = open(mask, "rb") if mask.exists() else None
    digest = sha256()
    with open(folder / "material/rows.u8", "rb") as file:
        while block := file.read(48 << 21):
            digest.update(block)
            r = np.frombuffer(block, "u1").reshape(-1, 48)
            keep = r[:, 22] == 1
            if core:
                keep &= np.frombuffer(core.read(1 << 21), "u1") == 1
            r = r[keep]
            n, formed = home[r[:, 24], r[:, 29]], r[:, 2] == 2
            s, m = r[~formed], r[formed]
            k = n[~formed] * 24 + s[:, 30]
            stock += [np.bincount(k, w, stock.shape[1]) for w in (None, s[:, 32])]
            k = ((n[formed] * 3 + (m[:, 34] & 3)) * 3 + (m[:, 34] >> 2)) * 2
            k += m[:, 23] == m[:, 3]
            equal = (m[:, 36] & 1) == (m[:, 36] >> 1 & 1)
            pair += [np.bincount(k, w, pair.shape[1]) for w in (None, equal)]
    name = folder.name + "/material/rows.u8"
    assert digest.hexdigest() == pins[name]["sha256"]
    stock, pair = stock.reshape(2, 157, 24), pair.reshape(2, 157, 3, 3, 2)
    return {
        "rows_sha256": digest.hexdigest(),
        "stock_trials": int(stock[0].sum()),
        "pair_trials": int(pair[0].sum()),
        "between_blocks": stock[:, :, CROSS].sum(axis=2).astype(int).tolist(),
        "single_pulses": stock[:, 1:25, BLOCK].astype(int).tolist(),
        "pair_pulses": pair[:, 1:25, 2, :2, 1].astype(int).tolist(),
    }


def currents(saved, pairs=True):
    """Reverse each port pulse. Count independent changes in units of their errors."""
    columns = []
    for name, scale in (("single_pulses", 1), ("pair_pulses", 2))[: 1 + pairs]:
        n, hit = np.array(saved[name], float)
        p = hit / n
        noise = scale**2 * p * (1 - p) / n
        columns.append(scale * (p[::2] - p[1::2]) / np.sqrt(noise[::2] + noise[1::2]))
    size = np.linalg.svd(np.hstack(columns), compute_uv=False)
    n, hit = np.array(saved["between_blocks"], float)
    silent = (hit - n / 2) / np.sqrt(n / 4)
    return {
        "directions": int((size > 5).sum()),
        "weakest_in_errors": round(float(size[-1]), 2),
        "silent_chi2": round(float(silent @ silent), 1),
        "silent_programs": len(n),
    }


def run():
    return {
        "journals": [journals(n) for n in LEVELS[:2]],
        "pass": [orders(n) for n in LEVELS[:3]],
        "support": [support(n) for n in LEVELS],
        "loops": [loops(n) for n in LEVELS],
        "least_informed": least_informed(),
        "flow": flow(),
        "events": events(),
        "currents": currents(json.loads(CLICKS.read_bytes())["level202-r13952"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--tally", type=Path, help="archived observations folder")
    args = parser.parse_args()
    if args.tally:
        cuts = {k: tally(args.tally / k) for k in ("level10", "level202-r13952")}
        CLICKS.write_text(json.dumps(cuts) + "\n")
    verify(HERE / "foundations.json", run(), args.write)
    print("Verified the finite checks of Reciprocal Seam v5.")
