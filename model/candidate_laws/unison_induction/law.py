"""Unison Induction, experimental repair and detector. The final law remains open."""

import base64
from contextlib import contextmanager
from hashlib import sha256
import json
import subprocess as sp
import zlib

import numpy as np

from ..chime import sphere
from ..unison import candidate, versions
from ..unison_loom import connection as field
from ..unison_spindle import law as spindle
from .slot import Induction, trigger

KERNEL = "5e1371f8276a9b01989c3dbc855c178da660f31d"


class Writer(versions.Versions):
    pending = None

    def pulse(self, active, ask):
        # A blank seal or a changed single without a captured hand reads low.
        sign = -ask.astype("i1")
        if self.pending is not None:
            if not np.array_equal(self.pending != 0, ask):
                raise ValueError("missing trigger")
            sign[self.pending > 0] = 1
            self.pending = None
        if np.any(ask & ~active):
            raise ValueError("halted")
        self.hands.append(sign)
        return sign


def appointments(base, loads, high, port):
    if high is None:
        return base[:3]
    _, order, ids = base[:3]
    i, j = np.array(order).T
    priority = ((high[i] | high[j]) & (loads[i] != loads[j])) | (port[i] == j) | (port[j] == i)
    rank = np.argsort(~priority, kind="stable")
    pairs = [order[k] for k in rank]
    peers = [[] for _ in loads]
    for u, v in pairs:
        peers[u].append(v)
        peers[v].append(u)
    return peers, pairs, ids[rank]


@contextmanager
def collider(root):
    """The Collider executes every load pass at the requested dynamic order."""

    def git(*args):
        return sp.check_output(["git", "-C", root, *args], text=True).strip()

    if git("rev-parse", "HEAD") != KERNEL or git("status", "--porcelain"):
        raise ValueError("unexpected Collider")
    with sp.Popen(
        ["node", spindle.HERE / "repair.mjs", root], stdin=sp.PIPE, stdout=sp.PIPE, text=True
    ) as proc:

        def serve(order, peers, loads, coins):
            msg = dict(order=order, visits=peers, start=loads.tolist(), coins=coins.tolist())
            print(json.dumps(msg), file=proc.stdin, flush=True)
            out, codes = json.loads(proc.stdout.readline())
            loads[:] = out
            return np.array(codes, np.uint8).reshape(len(loads), 3)

        try:
            yield serve
        finally:
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError("Collider failed")


def settle(level, seed, arm="minus", forward=None, fixture=None):
    """Use a Collider service for release, and reversed NumPy layers for replay."""
    return execute(Induction, level, seed, arm, forward, fixture)


def execute(carrier, level, seed, arm, forward, fixture, coil=None, *, protocol=None):
    if fixture is not None and level not in getattr(fixture, "levels", (0,)):
        raise ValueError("the supplied apparatus requires Level 0")
    with versions.active_reads(trigger):
        return _run(carrier, level, seed, arm, forward, fixture, coil, protocol)


def _run(carrier, level, seed, arm, forward, fixture, coil, protocol):
    if arm not in carrier.charges:
        raise ValueError("unknown arm")
    rng = np.random.default_rng(seed)
    faces = sphere.sphere(level).tolist()
    n = len(faces)
    loads = np.array([0, 1, 1, 1, 1, 1, 2], np.uint8)[rng.integers(7, size=n)]
    ballot = rng.permutation(n)
    settings = np.zeros(n, "<i4")
    settings[0] = int(loads[0] != 1)
    gate = np.zeros(n, "<i4")
    if fixture is not None:
        fixture.open(loads, ballot, settings)
        if fixture.earlier:
            gate[4] = 1
    log = dict(
        level=level,
        seed=seed,
        faces=faces,
        neighbors=sphere.adjacency(faces),
        ballots=ballot.tolist(),
        initial_loads=loads.tolist(),
    )
    base = candidate.appointments(log)
    log["partners"] = base[0]
    flood = sphere._flood(log["neighbors"])

    def consent():
        return sphere._consent(loads, np.asarray(log["neighbors"]).T, flood["latest_seal_version"])

    flags = [consent()]
    # Reuse the native colour convention and port pulses, without any
    # Spindle measurement or reset on this candidate.
    hand = spindle.Spindle(log, flags[0], None)
    writer = Writer(log, flags[0], None)
    mesh = field.Mesh(log)
    if protocol is not None:
        # Keep the original link and port indices. Log actual visits in lab.
        base = protocol.order(log, base)
    matter = carrier(loads, settings, np.random.default_rng([seed, 712, 0]), arm, mesh.ends)
    port = np.full(n, -1)
    m = len(mesh.ends)
    electric = np.zeros((m, 5, 5), complex)
    if coil is not None:
        coil(mesh, electric)
    transport = high = None
    reports = []
    while flags[-1] == 3:
        peers, order, idx = appointments(base, loads, high, port)
        first = sphere._layers(order, peers, forward is None)
        second = sphere._layers(order, peers, forward is not None)
        lo, hi = matter.meter(field.central(electric), rng.normal(size=(2, m)), field.S / 2)
        if fixture is not None:
            fixture.offers(len(reports), mesh.ends, lo, hi)
        if np.any(lo == hi):
            raise ArithmeticError("tie")
        coins = (lo[idx] > hi[idx]).astype(np.uint8)
        check = loads.copy()
        codes = (
            forward(order, peers, loads, coins)
            if forward is not None
            else sphere._pass(loads, first, coins)
        )
        np.testing.assert_array_equal(codes, sphere._pass(check, second, coins))
        np.testing.assert_array_equal(loads, check)
        a = np.array(order)[:, 0]
        words = codes[a, [peers[i].index(j) for i, j in order]].astype(int)
        gain = np.empty(m)
        gain[idx] = words // 3 % 3 - words // 27
        turns = hand.turns(lo, hi)
        if transport is None:
            transport = turns.copy()
        before = transport
        loops, grad = mesh.evaluate(transport)
        rate = field.channels(loops) + rng.normal(size=(mesh.size, 4)) / np.sqrt(field.S)
        if carrier.carry_columns:
            matter.contact(first, idx, codes, turns, before)
            extra, stamps = matter.carry(peers)
            transport, electric = mesh.step(transport, electric, gain + extra, grad)
        else:
            transport, electric = mesh.step(transport, electric, gain, grad)
            # A link update uses the opening loop and this link's gain only.
            matter.contact(first, idx, codes, turns, before, transport)
        close = matter.meter(field.central(electric), rng.normal(size=m), field.S)
        bands = matter.close(codes)
        high = bands > 0
        # Preset local instrument. After receipt of a double at the first
        # visit and two holds, ask for the second neighbour first.
        moved = (codes[:, 0] // 27 == 1) & np.all(codes // 3 % 3 == 2, axis=1)
        port = np.where((gate == 1) & moved, np.array(peers)[:, 1], -1)
        flags.append(consent())
        lab = np.column_stack(
            [peers, abs(bands), settings if not reports else np.full(n, -1), gate]
        ).astype("<i4")
        if carrier.carry_columns:
            lab = np.column_stack([lab, stamps]).astype("<i4")
        writer.pending = bands
        writer.repair(codes, lo, hi, rate, close, flags[-1], lab)
        reports.append((codes, lo, hi, rate, close, lab))
    T = len(reports)
    raw = np.concatenate([r[0] for r in reports], axis=1).tobytes() if T else b""
    opening = log["initial_loads"]
    log.update(
        passes=T,
        comparisons_per_observer=3 * T,
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
        stop_flags=flags,
        final_loads=loads.tolist(),
        schedules_checked=2,
        strict_repairs=min(opening.count(0), opening.count(2)),
        flood=flood,
        law=carrier.law + "_" + arm,
    )
    log["last_pass_gain"] = sphere.last_pass_gain(log).tolist()
    tape = {}
    for col, (name, shape) in enumerate(
        [
            ("lo", (m,)),
            ("hi", (m,)),
            ("rate", (mesh.size, 4)),
            ("close", (m,)),
            ("lab", (n, 6 + carrier.carry_columns)),
        ],
        1,
    ):
        tape[name] = np.asarray(
            [r[col] for r in reports], dtype="<i4" if name == "lab" else float
        ).reshape(T, *shape)
    book = writer.finish()
    versions.audit(log, tape, book)
    return log, tape, book
