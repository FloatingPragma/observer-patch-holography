"""One ternary register drives the paired charge, electric source and stop."""

import base64
from hashlib import sha256
import zlib
import numpy as np
from mpmath import mp
from ..chime import sphere
from ..unison import versions
from ..unison.candidate import appointments
from ..unison_loom import law as loom
from ..unison_loom.connection import Mesh, central, channels, S
from ..unison_spindle.law import Spindle
from .carrier import Carrier, SIZE, need

ARMS = ("fair", "balance")


def operate(level, seed, exchange, hand_stream, arm, collider, reverse):
    """Follow the parent service. Condition each pair of offers before committing it."""
    rng = np.random.default_rng(seed)
    faces = sphere.sphere(level).tolist()
    n = len(faces)
    initial = np.array([0, 1, 1, 1, 1, 1, 2], dtype=np.uint8)[rng.integers(7, size=n)]
    log = dict(
        level=level,
        seed=seed,
        faces=faces,
        neighbors=sphere.adjacency(faces),
        ballots=rng.permutation(n).tolist(),
        initial_loads=initial.tolist(),
    )
    visits, order, ind, sides, area = appointments(log)
    log["partners"] = visits
    layers = [sphere._layers(order, visits, rev) for rev in [False, True]]
    lower = np.array([i for i, j in order])
    position = np.array([visits[i].index(j) for i, j in order])
    loads = initial.copy()
    check = initial.copy()
    flood = sphere._flood(log["neighbors"])

    def stop_word():
        return sphere._consent(
            loads, np.asarray(log["neighbors"]).T, flood["latest_seal_version"]
        )

    flags = [stop_word()]
    writes = exchange(log, flags[0], np.random.default_rng([seed, hand_stream]))
    mesh = Mesh(log)
    material = Carrier(log, writes, seed, reverse)
    edge_count = len(sides)
    links = None
    electric = np.zeros((edge_count, 5, 5), complex)
    readings = {k: [] for k in ["lo", "hi", "rate", "close"]}
    journal = []
    while flags[-1] == 3:
        lo, hi = central(electric) + np.sqrt(2 / S) * rng.normal(size=(2, edge_count))
        if links is None:
            links = writes.turns(lo, hi)
        expected = material.move(links, arm, lo, hi)
        if np.any(lo == hi):
            raise ArithmeticError("unresolved comparator tie")
        winner = (lo[ind] > hi[ind]).astype(np.uint8)
        codes = (
            sphere._pass(loads, layers[0], winner)
            if collider is None
            else collider(order, visits, loads, winner)
        )
        if not np.array_equal(codes, sphere._pass(check, layers[1], winner)):
            raise ValueError("order dependence")
        code = codes[lower, position].astype(int)
        flux = np.empty(edge_count)
        flux[ind] = code // 3 % 3 - code // 27
        turns = writes.turns(lo, hi)
        if not journal:
            need(np.array_equal(links, turns), "opening conflict")
        need(np.array_equal(flux, expected), "beam current")
        need(np.array_equal(codes, material.events[-1][:, ::SIZE]), "charged load")
        writes.interact(codes, turns, links, flux)
        loops, grad = mesh.evaluate(links)
        rate = channels(loops) + rng.normal(size=(len(area), 4)) / np.sqrt(S)
        links, electric = mesh.step(links, electric, flux, grad)

        close = central(electric) + rng.normal(size=edge_count) / np.sqrt(S)
        flag = stop_word()
        writes.repair(codes, lo, hi, rate, close, flag, material.events[-1])
        journal.append(codes)
        for name, v in zip(readings, [lo, hi, rate, close]):
            readings[name].append(v)
        flags.append(flag)
    passes = len(journal)
    raw = np.concatenate(journal, axis=1).tobytes() if journal else b""
    log.update(
        passes=passes,
        comparisons_per_observer=3 * passes,
        records=base64.b64encode(zlib.compress(raw)).decode(),
        records_sha256=sha256(raw).hexdigest(),
        stop_flags=flags,
        final_loads=loads.tolist(),
        schedules_checked=2,
        strict_repairs=int(min(np.sum(initial == 0), np.sum(initial == 2))),
        flood=flood,
    )
    log["last_pass_gain"] = sphere.last_pass_gain(log).tolist()
    sphere.verify(log)
    tape = {
        k: np.asarray(v).reshape(
            (passes, len(area), 4) if k == "rate" else (passes, edge_count)
        )
        for k, v in readings.items()
    }
    tape["lab"] = np.array(material.events, dtype="<i4").reshape(passes, n, 3 * SIZE)
    return log, tape, writes.finish()


def trial(parent, level, seed, arm, service=None, reverse=False):
    need(arm in ARMS, "unknown charge response")
    base, stream = {"spindle": (Spindle, 638), "loom": (loom.Loom, 637)}[parent]
    with mp.workdps(160 if reverse else 96):
        sample = operate(level, seed, base, stream, arm, service, reverse)
    versions.audit(*sample)
    if arm == "fair" and reverse:
        control = loom.simulate(level, seed, exchange=base, hand_stream=stream)
        need(
            sample[0] == control[0]
            and all(np.array_equal(sample[1][k], v) for k, v in control[1].items()),
            "original field",
        )
        need(np.array_equal(sample[2]["hand"], control[2]["hand"]), "original signs")
    return sample
