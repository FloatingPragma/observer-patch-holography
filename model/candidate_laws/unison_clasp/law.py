"""Run all repairs from the opening. The control supplies the current without recoil."""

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
from ..unison_knot.memory import Knot
from ..unison_knot import records

LAW = "unison_clasp"
CONTROL = "unison_clasp_undepleted"


def power(m, errors):
    """Prepare one ray before learning its gain. No redraw on a tie."""
    x, d = (errors[0] + errors[1]) / 2, (errors[0] - errors[1]) / 2
    r2 = x * x + d * d
    if not np.all(np.isfinite(r2) & (d != 0) & (r2 > 0) & np.isfinite(m)):
        raise ArithmeticError("singular comparison")
    unit = np.array([x, d]) / np.sqrt(r2)
    return unit, r2, np.sqrt(r2 + 1 + 2 * np.abs(m))


def scatter(m, gain, ray, control=False):
    """The exchange precedes loop work and drift. Both outputs are used."""
    unit, r2, incoming = ray
    if not np.isin(gain, [-1, 0, 1]).all():
        raise ValueError("invalid transfer")
    outgoing = (
        incoming
        if control
        else np.sqrt(r2 + (1 - gain**2) + 2 * (np.abs(m) - m * gain))
    )
    return unit * outgoing


# Keep the Relay run loop explicit so its frozen reference implementation
# and receipts remain usable unchanged. The source supplies input draws only.
def _run(level, seed, forward, late, phase, source, instrument, control):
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
    writes = Knot(log, flags[0], source([seed, 638]), instrument, False)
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
        x_out, d_out = scatter(level_in, gain, probe, control)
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
    log["law"] = CONTROL if control else LAW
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
    control=False,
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
    control=False,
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
    if log.get("law") not in (LAW, CONTROL) or not np.array_equal(
        book.get("law"), log["law"]
    ):
        raise ValueError("expected a Clasp record")


def audit(log, tape, book):
    check(log, book)
    with versions.active_reads(trigger):
        return records.audit(log, tape, book)


def deliver(log, tape, book, home):
    check(log, book)
    with versions.active_reads(trigger):
        return records._deliver(log, tape, book, home)
