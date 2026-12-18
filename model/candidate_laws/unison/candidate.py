"""Unison. Two readings on a seam resolve its odd load and drive its meter."""

from hashlib import sha256
import base64
import json
from pathlib import Path
import zlib
import numpy as np
from ..chime import memory, sphere
from . import NAME
from .versions import Versions

__all__ = ["NAME", "run"]
TITLE = "Unison"
ROLE = "candidate"
ROOT = Path(__file__).parent / "records"


def appointments(log):
    ranks = log["ballots"]
    rows = log["neighbors"]
    order = [(i, j) for i, row in enumerate(rows) for j in row if i < j]
    order.sort(
        key=lambda e: tuple(sorted((ranks[a] for a in e), reverse=True)), reverse=True
    )
    visits = [[] for _ in rows]
    for i, j in order:
        visits[i].append(j)
        visits[j].append(i)
    sides, area, slots, _ = memory.chart(log)
    ind = np.array([slots[i, rows[i].index(j)] for i, j in order])
    if not np.array_equal(np.sort(ind), np.arange(len(sides))):
        raise ValueError
    return visits, order, ind, sides, area


def simulate(level=1, seed=None, *, receiver=None, meter=None, lab=None, drift_share=None, exchange=None):
    seed = 1801 + level if seed is None else seed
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
    journal_type = Versions if exchange is None else exchange
    writes = journal_type(log, flags[0], np.random.default_rng([seed, 637]))
    if receiver is not None:
        from .versions import Relay

        relay = Relay(log, receiver)
    edge_count = len(sides)
    x, p = np.sqrt(1.5) * rng.normal(size=(2, len(area)))
    h = 1 / 3
    s = h / (level + 1)
    root_weight = 1.0
    if meter is not None:
        if receiver is not None:
            raise ValueError("the original forecaster needs the original meter")
        area, root_weight, s = meter.open(log, sides)
    readings = {k: [] for k in ["lo", "hi", "rate", "close"]}
    local_reports = []
    if lab is not None:
        lab.open(log)
    journal = []
    while flags[-1] == 3:
        # Both ends measure the same directed difference at half the combined precision.
        delta = root_weight * memory.differences(x, sides, area)
        lo, hi = delta + np.sqrt(2 / s) * rng.normal(size=(2, edge_count))
        if np.any(lo == hi):
            raise ArithmeticError("unresolved comparator tie")
        winner = (lo[ind] > hi[ind]).astype(np.uint8)
        codes = sphere._pass(loads, layers[0], winner)
        if not np.array_equal(codes, sphere._pass(check, layers[1], winner)):
            raise ValueError("order dependence")
        code = codes[lower, position].astype(int)
        flux = np.empty(edge_count)
        flux[ind] = code // 3 % 3 - code // 27
        if exchange is not None:
            flux = writes.interact(codes, lo, hi, flux)
        p += memory.divergence(
            root_weight
            * (flux - h / 2 * delta + np.sqrt(s / 4) * rng.normal(size=edge_count)),
            sides,
            area,
        )
        if meter is not None:
            opening, impulse = meter.kick(x, p, len(journal) + 1, True)
        rate = p + rng.normal(size=len(p)) / np.sqrt(2 * s)
        # Experimental local exposures can weight the coherent drift alone.
        step = h if drift_share is None else h * drift_share()
        x += step * p + np.sqrt(s / 2) * rng.normal(size=len(x))
        delta = root_weight * memory.differences(x, sides, area)
        close = delta + rng.normal(size=edge_count) / np.sqrt(s)
        p += memory.divergence(
            root_weight
            * (-h / 2 * delta + np.sqrt(s / 4) * rng.normal(size=edge_count)),
            sides,
            area,
        )
        if meter is not None:
            final, _ = meter.kick(x, p, len(journal) + 1, False)
            rate = np.column_stack((opening, rate, final, impulse))
        flag = stop_word()
        local = None
        if lab is not None:
            writes.phase, local = lab.measure(len(journal) + 1)
            local_reports.append(local)
        writes.repair(codes, lo, hi, rate, close, flag, local)
        if meter is not None:
            meter.commit_rate(rate[:, 1])
        journal.append(codes)
        for name, v in zip(readings, [lo, hi, rate, close]):
            readings[name].append(v)
        flags.append(flag)
        if receiver is not None:
            relay.advance(journal, readings, writes.root[0], flag)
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
            (passes, len(area), 4)
            if meter is not None and k == "rate"
            else (passes, len(area) if k == "rate" else edge_count)
        )
        for k, v in readings.items()
    }
    if lab is not None:
        writes.phase = 0.0
        tape["lab"] = np.asarray(local_reports, dtype="<i4").reshape(
            passes, n, lab.width
        )
    return log, tape, writes.finish()


def run(level=1, seed=None):
    return simulate(level, seed)[:2]


def acquire():
    for address in [0, 1, 2, 3, "repeat"]:
        level, seed = (3, 2804) if address == "repeat" else (address, None)
        log, tape, writes = simulate(level, seed)
        folder = ROOT / str(address)
        folder.mkdir(parents=True, exist_ok=True)
        if (folder / "home.json").exists():
            if log != json.loads((folder / "home.json").read_text()):
                raise ValueError("changed home data")
            with np.load(folder / "pass.npz") as raw:
                if any(tape[k].tobytes() != raw[k].tobytes() for k in tape):
                    raise ValueError("changed pointer data")
        (folder / "home.json").write_text(
            json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
        )
        np.savez_compressed(folder / "pass.npz", **tape)
        np.savez_compressed(folder / "versions.npz", **writes)
        print(level, log["passes"], log["strict_repairs"], flush=True)


if __name__ == "__main__":
    acquire()
