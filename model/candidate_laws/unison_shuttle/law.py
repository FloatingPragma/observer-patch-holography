"""Shuttle. Let prior measured work rank the same fair Spindle contacts."""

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
from ..unison_spindle.electric_response.apparatus import Experiment


def priority(base, loads, last_close):
    peers, pairs, ids = base[:3]
    if last_close is None:
        return peers, pairs, ids
    a, b = np.array(pairs).T
    delta = loads[a].astype(int) - loads[b]
    score = delta * last_close[ids] - np.abs(delta) / 2
    keys = np.argsort(-score, kind="stable")
    order = [pairs[k] for k in keys]
    visits = [[] for _ in loads]
    for i, j in order:
        visits[i].append(j)
        visits[j].append(i)
    return visits, order, ids[keys]


def simulate(
    level,
    seed,
    polarity,
    forward=None,
    *,
    fixed=False,
    late=False,
    exchange=None,
    meter_stream=None,
    continuation=None,
    probe=None,
    offer_order=None,
):
    """Run to consent. Fixed and late are full replay controls."""
    rng = np.random.default_rng(seed)
    if meter_stream is not None and (
        exchange is None or exchange[0] < 1 or fixed or polarity
    ):
        raise ValueError("fresh meters require a controlled Shuttle release")
    if continuation is not None and (
        fixed or polarity or exchange is not None or meter_stream is not None
    ):
        raise ValueError("a new continuation requires an unmodified Shuttle run")
    meters = (
        None if meter_stream is None else np.random.default_rng([seed, meter_stream])
    )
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
    if probe is not None:
        probe.open(log, writes.root, mesh.ends, mesh.rings)
    electric = np.zeros((m, 5, 5), complex)
    transport = None
    last = None
    journal = []
    readings = []
    while flags[-1] == 3:
        if len(journal) == 1 and continuation is not None:
            # All subsequent contact draws and field-meter errors are fresh.
            rng = np.random.default_rng([seed, continuation])
        peers, order, ids = priority(base, loads, None if fixed else last)
        first = sphere._layers(order, peers, late)
        second = sphere._layers(order, peers, not late)
        writes.idx, writes.layers = ids, first
        # Optional conditional sampling of independent offer pairs. Fix the
        # sign before the draw. Only its order may change. A frozen tape can
        # also supply the raw swap mask, without seeing the comparisons.
        rank = None
        if offer_order is not None:
            if (
                fixed
                or polarity
                or any(
                    x is not None for x in (meter_stream, exchange, continuation, probe)
                )
            ):
                raise ValueError("offer conditioning requires unmodified Shuttle")
            rank = offer_order(len(journal), tuple(order), ids.copy(), loads.copy())
        errors = np.sqrt(2 / field.S) * rng.normal(size=(2, m))
        if rank is not None:
            mode, mask = rank
            if mode not in ("sign", "swap") or mask.shape != (m,) or mask.dtype != bool:
                raise ValueError("invalid offer permutation")
            flip = mask if mode == "swap" else mask != (errors[0] > errors[1])
            errors[:, flip] = errors[::-1, flip]
        fresh = meters is not None and len(journal) >= exchange[0]
        if fresh:
            # Keep the old contrast. Replace the independent common error
            # with a new draw of equal variance before any winner is read.
            difference = (errors[0] - errors[1]) / 2
            average = meters.normal(size=m) / np.sqrt(field.S)
            errors = np.stack([average + difference, average - difference])
        lo, hi = field.central(electric) + errors
        if exchange is not None and len(journal) + 1 == exchange[0]:
            edges = exchange[1]
            lo[edges], hi[edges] = hi[edges], lo[edges]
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
        if fresh:
            # The matched stream still advances past the unused loop draw.
            loop_noise = meters.normal(size=loop_noise.shape)
        rate = field.channels(loops) + loop_noise / np.sqrt(field.S)
        if probe is not None:
            probe.depart(lambda hands: transport @ hands)
        transport, electric = mesh.step(transport, electric, gain, gradient)
        if probe is not None:

            def trip(edge, reverse, hands):
                hops = transport[edge].copy()
                hops[reverse] = field.adj(hops[reverse])
                return hops @ hands

            probe.arrive(lambda hands: field.adj(transport) @ hands, trip)
        if polarity and not journal:
            electric += Experiment(False, polarity).pulse(mesh)
        last = field.central(electric) + rng.normal(size=m) / np.sqrt(field.S)
        flags.append(consent())
        observed = np.asarray(peers, dtype="<i4")
        writes.repair(codes, lo, hi, rate, last, flags[-1], None if fixed else observed)
        if probe is not None:
            probe.write(writes.root)
        readings.append((lo, hi, rate, last, observed))
        journal.append(codes)
    t = len(journal)
    if exchange is not None and not 1 <= exchange[0] <= t:
        raise ValueError("unreached intervention")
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
        if name == "lab" and fixed:
            continue
        tape[name] = np.asarray(
            [v[j] for v in readings], dtype="<i4" if name == "lab" else float
        ).reshape(t, *shape)
    return log, tape, writes.finish()


def settle(
    level,
    seed,
    collider,
    polarity=0,
    *,
    exchange=None,
    meter_stream=None,
    continuation=None,
    probe=None,
    offer_order=None,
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
            return simulate(
                level,
                seed,
                polarity,
                serve,
                exchange=exchange,
                meter_stream=meter_stream,
                continuation=continuation,
                probe=probe,
                offer_order=offer_order,
            )
        finally:
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError("Collider service failed")
