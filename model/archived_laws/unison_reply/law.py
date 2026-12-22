"""Full Thread evolution with one changed priority. The Collider serves each write."""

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

LAW = "unison_reply"


def priority(base, loads, last_close, previous):
    peers, pairs, ids = base[:3]
    if last_close is None:
        return peers, pairs, ids
    a, b = np.array(pairs).T
    delta = loads[a].astype(int) - loads[b]
    if np.any((loads != 1) & (previous != 0)):
        raise ValueError("sign on a nonsingle")
    score = (
        delta * last_close[ids] - np.abs(delta) * (1 + previous[a] + previous[b]) / 2
    )
    keys = np.argsort(-score, kind="stable")
    order = [pairs[k] for k in keys]
    visits = [[] for _ in loads]
    for i, j in order:
        visits[i].append(j)
        visits[j].append(i)
    return visits, order, ids[keys]


def _run(level, seed, forward, late, phase, exchange):
    rng = np.random.default_rng(seed)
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
    writes = spindle.Spindle(log, flags[0], np.random.default_rng([seed, 638]))
    mesh = field.Mesh(log)
    m = len(mesh.ends)
    if exchange is not None and (
        level != 0 or exchange not in ((3, 9), (3, 10), (3, 9, 10))
    ):
        raise ValueError("unknown offer control")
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
        lo, hi = field.central(electric) + errors
        # Supplied control acts on the two actual offers before either is used.
        if exchange is not None and len(journal) + 1 == exchange[0]:
            for e in exchange[1:]:
                lo[e], hi[e] = hi[e], lo[e]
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
        turns = writes.turns(lo, hi)
        if transport is None:
            transport = turns.copy()
        writes.interact(codes, turns, transport, gain)
        loops, gradient = mesh.evaluate(transport)
        loop_noise = rng.normal(size=(mesh.size, 4))
        rate = field.channels(loops) + loop_noise / np.sqrt(field.S)
        transport, electric = mesh.step(transport, electric, gain, gradient)
        last = field.central(electric) + rng.normal(size=m) / np.sqrt(field.S)
        flags.append(consent())
        observed = np.asarray(peers, dtype="<i4")
        writes.repair(codes, lo, hi, rate, last, flags[-1], observed)
        readings.append((lo, hi, rate, last, observed))
        journal.append(codes)
    t = len(journal)
    if exchange is not None and t < exchange[0]:
        raise ValueError("sphere settled before the offer control")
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
    log["law"] = LAW
    book = writes.finish()
    book["law"] = np.array(LAW)
    return log, tape, book


def simulate(level, seed, *, late=True, phase=None, exchange=None):
    with versions.active_reads(trigger):
        return _run(level, seed, None, late, phase, exchange)


def settle(level, seed, collider, *, phase=None, exchange=None):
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
                return _run(level, seed, serve, False, phase, exchange)
        finally:
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError("Collider service failed")
