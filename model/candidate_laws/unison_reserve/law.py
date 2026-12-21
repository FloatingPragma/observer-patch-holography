"""An integer central field with a finite bank and routed work.

The Unison Reserve candidate has its own initialization and readout.
The final law remains open.
"""

import base64
from hashlib import sha256
import zlib

import numpy as np
from ..chime import sphere
from ..unison import versions
from ..unison.candidate import appointments
from ..unison_loom.connection import Mesh, S, H, Y, channels
from ..unison_spindle.law import Spindle


def require(test, name):
    if not test:
        raise ValueError(name)


class Account:
    """The two ends share an edge bank. Incoming pulses use half units."""

    def __init__(self, log, limit, extra=0):
        self.M = (limit + 2) // 3
        self.W = 2 * (self.M + limit) - 1 + extra
        visits, order, idx, sides, _ = appointments(log)
        self.idx = idx
        self.lo, self.hi = np.array(order)[np.argsort(idx)].T
        self.left = np.array([visits[i].index(j) for i, j in zip(self.lo, self.hi, strict=True)])
        self.right = np.array([visits[j].index(i) for i, j in zip(self.lo, self.hi, strict=True)])
        self.x = np.zeros(len(sides), dtype=np.int64)
        self.bank = np.full_like(self.x, self.M**2)
        self.pulses = np.zeros((len(visits), 3), dtype=np.int64)
        self.slot = np.empty_like(self.pulses)
        self.slot[self.lo, self.left] = self.slot[self.hi, self.right] = np.arange(len(sides))
        self.base = self.energy(np.array(log["initial_loads"]))

    def energy(self, loads):
        # Twice the work to keep both split pulses integral.
        return (
            int(self.pulses.sum())
            + 2 * int((self.bank + self.x**2).sum())
            + self.W * int(np.count_nonzero(loads != 1))
        )

    def propose(self, start, layers, coins, plan=None):
        """Learn the two incoming loads at each appointment before offering.
        The actual codes and new loads come from the Collider service.
        """
        tentative = start.astype(int)
        arrivals = self.pulses[self.lo, self.left] + self.pulses[self.hi, self.right]
        picks = coins < 0.5
        for ids, i, j, _, _ in layers:
            k = self.idx[ids]
            a, b = tentative[i], tentative[j]
            diff = b - a
            odd = abs(diff) == 1
            g = np.where(odd, diff, 0)
            x = self.x[k]
            trial = x + g
            affordable = (abs(trial) <= self.M) | (abs(trial) < abs(x))
            # The number of ways to share b half units between two boxes is b+1.
            keep = 2 * self.bank[k] + arrivals[k] + 1
            jump = np.where(affordable, keep + 2 * (x * x - trial * trial), 0)
            change = coins[k] * (keep + jump) < jump
            if plan is not None:
                change = plan[k] != 0
                require(np.all(~change | (odd & affordable)), "unavailable motion")
            target = np.where(change, b, a)
            picks[k] = np.where(odd, 2 * target > a + b, picks[k])
            tentative[i] = (a + b) // 2 + ((a + b) % 2) * picks[k]
            tentative[j] = a + b - tentative[i]
        return picks, tentative

    def pay(self, codes, loads):
        word = codes[self.lo, self.left].astype(int)
        before, other = word // 27, word // 9 % 3
        strict = abs(before - other) == 2
        f = word // 3 % 3 - before
        new = self.x + f
        require(
            np.all(strict | (f == 0) | (abs(new) <= self.M) | (abs(new) < abs(self.x))), "capacity"
        )
        available = self.bank + self.W * strict + self.x**2 - new**2
        keep = np.maximum(0, self.M**2 - new**2)
        pulse = available - keep
        require(np.all(pulse >= 0), "unfunded strict repair")
        # Each endpoint adds half the surplus to its incoming signal,
        # turns one slot forward and sends to that slot's peer.
        out = np.roll(self.pulses + pulse[self.slot], 1, axis=1)
        self.pulses[self.lo, self.left] = out[self.hi, self.right]
        self.pulses[self.hi, self.right] = out[self.lo, self.left]
        self.x, self.bank = new, keep
        require(self.energy(loads) == self.base, "lost work")
        return f


def loop_plan(account, repeat):
    stages = []
    for _ in range(repeat):
        stages += [[(0, 1), (1, 2), (2, 3), (3, 4)], [(0, 4)]]
    if not stages:
        stages.append([])
    stages[-1].append((1, 5))
    phases = []
    for moves in stages:
        p = np.zeros_like(account.x)
        for i, j in moves:
            (k,) = np.flatnonzero((account.lo == i) & (account.hi == j))
            p[k] = 1
        phases.append(p)
    phases.append(np.zeros_like(account.x))
    return phases


def settle(level, seed, *, limit=None, extra=0, repeat=None, service=None, reverse=False):
    """Use a supplied one-pair preparation only when repeat is specified."""
    rng = np.random.default_rng(seed)
    hands = np.random.default_rng([seed, 638])
    clicks = np.random.default_rng([seed, 639])
    faces = sphere.sphere(level).tolist()
    n = len(faces)
    if limit is None:
        limit = n // 2
    require(type(limit) is int and 1 <= limit <= n // 2, "pair bound")
    require(type(extra) is int and extra in (-1, 0, 2), "supply")
    loads = np.array([0, 1, 1, 1, 1, 1, 2], dtype="u1")[rng.integers(7, size=n)]
    ballot = rng.permutation(n)
    if repeat is not None:
        require(
            level == 0 and type(repeat) is int and 0 <= repeat <= (limit + 2) // 3, "preparation"
        )
        ballot = np.arange(n)[::-1]
        loads.fill(1)
        loads[0], loads[5] = 2, 0
    pairs = int(min(np.sum(loads == 0), np.sum(loads == 2)))
    require(pairs <= limit, "preparation exceeds capacity")
    log = dict(
        level=level,
        seed=seed,
        faces=faces,
        neighbors=sphere.adjacency(faces),
        initial_loads=loads.tolist(),
        ballots=ballot.tolist(),
    )
    visits, order, idx, sides, area = appointments(log)
    log["partners"] = visits
    layers = sphere._layers(order, visits, reverse)
    check = sphere._layers(order, visits, not reverse)
    account = Account(log, limit, extra)
    script = None if repeat is None else loop_plan(account, repeat)
    flood = sphere._flood(log["neighbors"])

    def stop():
        return sphere._consent(loads, np.asarray(log["neighbors"]).T, flood["latest_seal_version"])

    flags = [stop()]
    writes = Spindle(log, flags[0], hands)
    mesh = Mesh(log)
    journal = []
    rows = {key: [] for key in ("lo", "hi", "close", "rate", "lab")}
    links = None
    while flags[-1] == 3:
        t = len(journal)
        forced = None if script is None else script[t]
        winner, forecast = account.propose(loads, layers, rng.random(len(sides)), forced)
        # Condition just the contrast, retaining the opening mean's calibration.
        pair = account.x + np.sqrt(2 / S) * rng.normal(size=(2, len(sides)))
        switch = (pair[0] > pair[1]) != winner
        pair[:, switch] = pair[::-1, switch]
        lo, hi = pair
        require(np.all(lo != hi), "tie")
        old = loads.copy()
        coins = winner[idx].astype("u1")
        codes = (
            sphere._pass(loads, layers, coins)
            if service is None
            else service(order, visits, loads, coins)
        )
        require(
            np.array_equal(codes, sphere._pass(old, check, coins))
            and np.array_equal(loads, forecast)
            and np.array_equal(loads, old),
            "contact replay",
        )
        f = account.pay(codes, loads)
        turns = writes.turns(lo, hi)
        if links is None:
            links = turns.copy()
        writes.interact(codes, turns, links, f)
        rate = channels(mesh.loops(links)) + rng.normal(size=(len(area), 4)) / np.sqrt(S)
        # Central drift only. The measured loops exert no magnetic force here.
        links = links * np.exp(H * account.x[:, None] * Y.diagonal())[:, None, :]
        close = account.x + rng.normal(size=len(sides)) / np.sqrt(S)
        lab = clicks.binomial(account.pulses, 0.5)
        require(int(lab.max()) < 2**31, "counter overflow")
        lab = lab.astype("<i4")
        flags.append(stop())
        writes.repair(codes, lo, hi, rate, close, flags[-1], lab)
        journal.append(codes)
        for k, v in dict(lo=lo, hi=hi, rate=rate, close=close, lab=lab).items():
            rows[k].append(v)
    T = len(journal)
    require(script is None or T == len(script), "wrong collision")
    raw = np.concatenate(journal, axis=1).tobytes() if T else b""
    log.update(
        passes=T,
        comparisons_per_observer=3 * T,
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
        stop_flags=flags,
        final_loads=loads.tolist(),
        schedules_checked=2,
        strict_repairs=pairs,
        flood=flood,
    )
    log["last_pass_gain"] = sphere.last_pass_gain(log).tolist()
    sphere.verify(log)
    tape = {}
    for key, seq in rows.items():
        tail = {"rate": (len(area), 4), "lab": (n, 3)}.get(key, (len(sides),))
        tape[key] = np.asarray(seq, dtype="<i4" if key == "lab" else float).reshape((T,) + tail)
    result = log, tape, writes.finish()
    versions.audit(*result)
    return result
