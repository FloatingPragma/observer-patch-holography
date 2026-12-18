"""Acquire deterministic receipts. No archived inputs of another law are used."""

from pathlib import Path
import json
import time
import numpy as np
from . import (
    ticks,
    clock,
    comparisons,
    conditioning,
    memory,
    observations,
    ports,
    sky,
    sphere,
)

ROOT = Path(__file__).parent / "records"
COUNTS = (4096, 1024, 192, 32)


def dump(path, obj):
    path.write_text(
        json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    )


def acquire(level, root=ROOT):
    start = time.monotonic()
    dest = root / str(level)
    dest.mkdir(exist_ok=True, parents=True)
    log = sphere.settle(level, 1801 + level)
    stamps = ticks.Receipts(log)
    tape = memory.monitor(log, 200 + level, receipts=stamps)
    np.savez_compressed(dest / "ticks.npz", **stamps.packet())
    muted = memory.monitor(log, 200 + level, mute_release=True)
    assert all(
        np.array_equal(tape[k], muted[k]) for k in ("edge", "rate", "kick", "early")
    )
    np.save(dest / "muted.npy", muted["late"])
    dump(dest / "home.json", log)
    np.savez_compressed(dest / "monitor.npz", **tape)
    dump(dest / "sky.json", sky.measure(log))
    dump(dest / "tags.json", comparisons.tags(log))
    dump(
        dest / "clock.json", clock.audit(log, memory.reports_at_gates(log, tape))["raw"]
    )
    tag = dict(
        level=level,
        cell=0,
        seed=log["seed"],
        seal=log["comparisons_per_observer"],
        passes=log["passes"],
        records_sha256=log["records_sha256"],
    )
    dump(dest / "ports.json", ports.audit(tag))
    basis = conditioning.modes(log)
    print(level, observations.primary(log, tape, basis), flush=True)
    seed = 50000 + level * 10000
    packet = observations.followups(log, seed, COUNTS[level], basis)
    np.savez_compressed(
        dest / "receiver.npz",
        reports=packet,
        first_seed=seed,
        lag=tape["lag"],
        axes=basis[1][:, :3],
    )
    print(
        level,
        "duration",
        time.monotonic() - start,
        observations.analyze_trials(packet, basis, 2**level),
        observations.wick(packet),
        flush=True,
    )


if __name__ == "__main__":
    for level in range(4):
        acquire(level)
