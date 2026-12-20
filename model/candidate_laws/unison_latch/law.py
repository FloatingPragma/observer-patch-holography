"""Run all repairs from the opening. One pair per strict repair."""

import base64
from hashlib import sha256
import json
from subprocess import PIPE, Popen
import zlib

import numpy as np

from ..chime import sphere
from ..unison.candidate import appointments
from ..unison_loom import connection as field
from ..unison_spindle import law as spindle
from ..unison import versions
from ..unison_thread.law import trigger

from ..unison_reply.law import priority
from ..unison_knot.memory import Knot, Signs
from ..unison_clasp.law import power, scatter
from ..unison_weave.law import TEST
from ..unison_knot import records

LAW = "unison_latch"
TAGS = {None: LAW, "separate": LAW + "_separate", "undepleted": LAW + "_undepleted"}


class Latch(Knot):
    """Use Knot's exact two-hand projection only on a matching."""

    def interact(self, codes, turns, links, flux):
        if self.pending is not None:
            raise ValueError("uncommitted result")
        self.tags = np.arange(self.n)
        self.tick()
        for ids, i, j, left, _ in self.layers:
            k = self.idx[ids]
            w = codes[i, left]
            if not self.control:
                strict = (w == 22) | (w == 58)  # 02 or 20 to 11
                for a, b in zip(i[strict], j[strict], strict=True):
                    self.signs.touch(int(self.tags[a]), int(self.tags[b]))
            a = turns[k] @ self.word[i, :, None]
            b = field.adj(turns[k]) @ self.word[j, :, None]
            changed = flux[k] != 0
            swap = changed[:, None, None]
            self.word[i] = np.where(swap, field.adj(links[k]) @ b, a)[:, :, 0]
            self.word[j] = np.where(swap, links[k] @ a, b)[:, :, 0]
            x, y = i[changed], j[changed]
            self.tags[x], self.tags[y] = self.tags[y], self.tags[x]
        ask = versions.changes(codes)
        rays = np.zeros((self.n, 5), dtype="<c16")
        for a in np.flatnonzero(ask):
            v = (
                None
                if self.instrument is None
                else self.instrument(len(self.views) + 1, int(a))
            )
            rays[a] = TEST[int(self.basis[a])] if v is None else v
            if not abs(np.vdot(rays[a], rays[a]) - 1) < 1e-11:
                raise ValueError("expected a sharp analyser")
        self.views.append(rays)
        # A strict pair consists of two singles at changed homes.
        # Each stays a single even if it crosses again before the read.
        paired = {i for i, partners in enumerate(self.signs.graph) if partners}
        if any(len(self.signs.graph[i]) != 1 for i in paired) or not paired.issubset(
            self.tags[ask]
        ):
            raise ValueError("pair would survive or require a larger memory")
        self.pending = self.sample(ask, rays)
        if set(self.signs.effects) != paired:
            raise ValueError("unread pair")
        self.signs = Signs(self.n)


# Keep the Relay run loop explicit so its frozen reference implementation
# and receipts remain usable unchanged. The source supplies input draws only.
def _run(level, seed, forward, late, phase, source, instrument, control):
    if control not in TAGS:
        raise ValueError("unknown control")
    rng = source(seed)
    faces = sphere.sphere(level).tolist()
    n = len(faces)
    initial = np.array([0, 1, 1, 1, 1, 1, 2], np.uint8)[rng.integers(7, size=n)]
    log = dict(
        level=level,
        seed=seed,
        faces=faces,
        neighbors=sphere.adjacency(faces),
        ballots=rng.permutation(n).tolist(),
        initial_loads=initial.tolist(),
    )
    base = appointments(log)
    log["partners"] = base[0]
    loads = initial.copy()
    check = initial.copy()
    flood = sphere._flood(log["neighbors"])
    links = np.asarray(log["neighbors"]).T

    def consent():
        return sphere._consent(loads, links, flood["latest_seal_version"])

    flags = [consent()]
    writes = Latch(
        log, flags[0], source([seed, 638]), instrument, control == "separate"
    )
    mesh = field.Mesh(log)
    m = len(mesh.ends)
    # An optional intervention changes only one incoming preparation.
    if phase is not None:
        home, angle = phase
        if not (0 <= home < n and np.isfinite(angle)):
            raise ValueError("invalid preparation")
        writes.word[home, 3:] *= np.exp(1j * angle)
    electric = np.zeros((m, 5, 5), complex)
    transport = None
    last = None
    journal = []
    readings = []
    while flags[-1] == 3:
        previous = writes.hands[-1] if writes.hands else None
        peers, order, ids = priority(base, loads, last, previous)
        first = sphere._layers(order, peers, late)
        second = sphere._layers(order, peers, not late)
        writes.idx, writes.layers = ids, first
        errors = np.sqrt(2 / field.S) * rng.normal(size=(2, m))
        level_in = field.central(electric)
        probe = power(level_in, errors)
        lo, hi = level_in + errors
        if (lo == hi).any():
            raise ArithmeticError("opening tie")
        coins = (lo[ids] > hi[ids]).astype(np.uint8)
        if forward is not None:
            codes = forward(order, peers, loads, coins)
        else:
            codes = sphere._pass(loads, first, coins)
        np.testing.assert_array_equal(codes, sphere._pass(check, second, coins))
        np.testing.assert_array_equal(loads, check)
        a = np.asarray(order)[:, 0]
        slots = [peers[i].index(j) for i, j in order]
        code = codes[a, slots].astype(int)
        gain = np.empty(m)
        gain[ids] = code // 3 % 3 - code // 27
        x_out, d_out = scatter(level_in, gain, probe, control == "undepleted")
        turns = writes.turns(d_out, -d_out)
        if transport is None:
            unit, _, radius = probe
            d_in = unit[1] * radius
            transport = writes.turns(d_in, -d_in)
        writes.interact(codes, turns, transport, gain)
        loops, gradient = mesh.evaluate(transport)
        loop_noise = rng.normal(size=(mesh.size, 4))
        rate = field.channels(loops) + loop_noise / np.sqrt(field.S)
        transport, electric = mesh.step(transport, electric, gain, gradient)
        last = field.central(electric) + x_out
        flags.append(consent())
        observed = np.asarray(peers, dtype="<i4")
        writes.repair(codes, lo, hi, rate, last, flags[-1], observed)
        readings.append((lo, hi, rate, last, observed))
        journal.append(codes)
    t = len(journal)
    raw = np.concatenate(journal, axis=1).tobytes() if journal else b""
    log.update(
        passes=t,
        comparisons_per_observer=3 * t,
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
        stop_flags=flags,
        final_loads=loads.tolist(),
        schedules_checked=2,
        strict_repairs=int(min(sum(initial == 0), sum(initial == 2))),
        flood=flood,
    )
    log["last_pass_gain"] = sphere.last_pass_gain(log).tolist()
    tape = {}
    for j, (name, shape) in enumerate(
        [
            ("lo", (m,)),
            ("hi", (m,)),
            ("rate", (mesh.size, 4)),
            ("close", (m,)),
            ("lab", (n, 3)),
        ]
    ):
        tape[name] = np.asarray(
            [v[j] for v in readings], dtype="<i4" if name == "lab" else float
        ).reshape(t, *shape)
    tape["view"] = np.asarray(writes.views, dtype="<c16").reshape(t, n, 5)
    log["law"] = TAGS[control]
    book = writes.finish()
    book["law"] = np.array(log["law"])
    return log, tape, book


def simulate(
    level,
    seed,
    *,
    late=True,
    phase=None,
    source=np.random.default_rng,
    instrument=None,
    control=None,
):
    with versions.active_reads(trigger):
        return _run(level, seed, None, late, phase, source, instrument, control)


def settle(
    level,
    seed,
    collider,
    *,
    phase=None,
    source=np.random.default_rng,
    instrument=None,
    control=None,
):
    """Use the Collider at every pass, sending both new orders and new slots."""
    with Popen(
        ["node", spindle.HERE / "repair.mjs", collider],
        stdin=PIPE,
        stdout=PIPE,
        text=True,
    ) as proc:

        def serve(order, visits, loads, winner):
            message = dict(
                order=order, visits=visits, start=loads.tolist(), coins=winner.tolist()
            )
            print(json.dumps(message), file=proc.stdin, flush=True)
            final, codes = json.loads(proc.stdout.readline())
            loads[:] = final
            return np.array(codes, np.uint8).reshape(len(loads), 3)

        try:
            with versions.active_reads(trigger):
                return _run(
                    level, seed, serve, False, phase, source, instrument, control
                )
        finally:
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError("Collider service failed")


def check(log, book):
    if log.get("law") not in TAGS.values() or not np.array_equal(
        book.get("law"), log["law"]
    ):
        raise ValueError("expected a Latch record")


def audit(log, tape, book):
    check(log, book)
    with versions.active_reads(trigger):
        return records.audit(log, tape, book)


def deliver(log, tape, book, home):
    check(log, book)
    with versions.active_reads(trigger):
        return records._deliver(log, tape, book, home)
