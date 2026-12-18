"""First round trips in the authenticated active-version ancestry of Loom.

Use the completed inboxes, never a coordinate, latch time or field trajectory.
A bit in the recurrence tags ancestry, not an additional payload on the law.
Replay a changed digest separately to check the propagation of every relay.
"""
from hashlib import sha256
import json

import numpy as np

from ..chime import memory, sphere
from ..unison.versions import hashes
from ..unison_dwell.read import receive
from . import tick
from .law import BOOKINGS, HERE


def ancestry(links, writes, start=1, origin=0):
    """Offsets of first imports. Relay i tags only its first qualifying root."""
    if not 1 <= start <= writes:
        raise ValueError("need an active starting version")
    n = len(links)
    outward = [None]*n
    returned = [None]*n
    outward[origin] = returned[origin] = 0
    marks = [0]*n
    marks[origin] = 1 << origin
    for lag in range(1, writes-start+1):
        update = [marks[i] | marks[a] | marks[b] | marks[c]
                  for i, (a, b, c) in enumerate(links)]
        for i, label in enumerate(update):
            if label & (1 << origin) and outward[i] is None:
                outward[i] = lag
                update[i] |= 1 << i
            if (update[origin] >> i) & 1 and returned[i] is None:
                returned[i] = lag
        marks = update
        if marks[origin] == (1 << n)-1:
            break
    return outward, returned


def active_chain(info, tape, signs, digest):
    """Repack local bytes independently of the inbox's Versions.repair replay."""
    n, t = len(info["faces"]), info["passes"]
    links = np.array(info["neighbors"], dtype="<i4")
    faces = np.array(info["faces"], dtype="<i4")
    parents = np.column_stack([np.arange(n), links])
    slots = memory.chart(info)[2]
    flags = np.array(info["stop_flags"], dtype="u1")
    root = hashes(np.arange(n, dtype="<i4"), faces, links,
                  np.array(info["partners"], dtype="<i4"),
                  np.array(info["initial_loads"], dtype="u1"),
                  np.array(info["ballots"], dtype="<i4"), np.full(n, flags[0], "u1"))
    codes = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2)
    columns = [codes]
    for name in ("lo", "hi", "rate", "close"):
        ids = faces if name == "rate" else slots
        col = np.ascontiguousarray(tape[name][:, ids], dtype="<f8")
        columns.append(col.view("u1").reshape(t, n, -1))
    columns.extend([np.broadcast_to(flags[1:, None, None], (t, n, 1)),
                    np.asarray(signs, dtype="i1").view("u1")[:, :, None]])
    payload = np.concatenate(columns, axis=-1)
    roots = [root]
    for block in payload:
        roots.append(hashes(roots[-1][parents], block))
    if sha256(roots[-1].tobytes()).hexdigest() != digest:
        raise ValueError("unmatched active commitments")
    return parents, payload, np.stack(roots)


def control(parents, payload, roots, outward, returned, origin=0):
    """Hold every payload fixed. Isolate the change through each relay in turn."""
    n = len(parents)
    altered = roots[1].copy()
    altered[origin, 0] ^= 1
    waves = [altered]
    for block in payload[1:]:
        waves.append(hashes(waves[-1][parents], block))
    changed = (np.stack(waves) != roots[1:]).any(axis=-1)
    first = [int(v.argmax()) if v.any() else None for v in changed.T]
    if first != outward:
        raise ValueError("changed launch and outward ancestry disagree")
    for i, lag in enumerate(outward):
        if i == origin or lag is None:
            continue
        # Restore all other roots at this cut, even those reached earlier.
        state = roots[1+lag].copy()
        state[i] = waves[lag][i]
        affected = np.zeros(n, dtype=bool)
        affected[i] = True
        found = None
        for step in range(2+lag, len(roots)):
            affected = affected[parents].any(axis=1)
            update = roots[step].copy()
            update[affected] = hashes(state[parents[affected]], payload[step-1, affected])
            state = update
            if not np.array_equal(state[origin], roots[step, origin]):
                found = step-1
                break
        if found != returned[i]:
            raise ValueError("isolated relay and return ancestry disagree")


def read(key):
    info, tape, signs, receipts = receive(HERE/"records"/key)
    if receipts != json.loads((HERE/"manifest.json").read_bytes())[key]["receipts"]:
        raise ValueError("different delivery")
    digest = receipts[0]["active_sha256"]
    t = info["passes"]
    outward, returns = ancestry(info["neighbors"], t)
    parents, payload, roots = active_chain(info, tape, signs, digest)
    control(parents, payload, roots, outward, returns)
    # Repeat with each neighbour as origin through the fifth active write.
    homes = [0, *info["neighbors"][0]]
    local = [[returns[i] for i in homes]]
    for origin in homes[1:]:
        a, b = ancestry(info["neighbors"], min(t, 5), origin=origin)
        control(parents, payload[:5], roots[:6], a, b, origin=origin)
        local.append([b[i] for i in homes])
    # Only this auxiliary comparison assigns an intensity counter.
    degree = np.bincount(np.ravel(info["faces"]))
    corner = min(v for v in info["faces"][0] if degree[v] == 6)
    counts = tick.counter(np.cumsum(tick.measure(tape["rate"][:, corner, 2:])))
    elapsed = [None if v is None else int(counts[v]-counts[0]) for v in returns]
    far = max((i for i, v in enumerate(returns) if v is not None), key=returns.__getitem__)
    witness = dict(relay=far, start_root=roots[1, 0].tobytes().hex(),
                   relay_root=roots[1+outward[far], far].tobytes().hex(),
                   return_root=roots[1+returns[far], 0].tobytes().hex())
    return dict(active_sha256=digest, start=1, last_active=t, origin=0, corner=corner,
                relay_count=len(returns)-1, reached=len(returns)-outward.count(None)-1,
                completed=len(returns)-returns.count(None)-1, witness=witness,
                outward=outward, round_trip=returns, rate_ticks=elapsed,
                tick_writes=(np.flatnonzero(np.diff(counts, prepend=0))+1).tolist(),
                local_homes=homes, local_round_trip=local)


def run():
    return {key: read(key) for key in (f"L{l}-{s}" for l, s in BOOKINGS)}


if __name__ == "__main__":
    result = run()
    (HERE/"journal_range.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
