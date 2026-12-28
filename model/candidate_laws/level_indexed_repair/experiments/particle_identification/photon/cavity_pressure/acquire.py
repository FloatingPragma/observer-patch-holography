"""Acquire freely recurring single flights, three-door wall assays and common capture prices."""

from collections import deque
import ctypes
from dataclasses import replace
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from sphere202 import Settlement, distances, front_opening, peers  # noqa: E402
from continuation import advance_reserved as admit, reserve  # noqa: E402
from photon.angular_aperture.work.acquire import words  # noqa: E402
from engine import FIELDS, View, native  # noqa: E402

W, T, LAST = 2035, 160, 417


def plan(i, balanced):
    sides = peers(W)
    a, b, c = [sides[(i + j) % 3] for j in range(3)]
    source_doors = peers(a)
    at = source_doors.index(W)
    x, y = [source_doors[(at + j) % 3] for j in (1, 2)]
    path = [a, W, b, W, c, W, a, x] if balanced else [a, W, a, x, a, y, a, W, b, W, c]
    used = set(path[:-1]) | {160, 162, 167, 185}
    region = {2 * h + j for h in distances(14) for j in range(2)}
    todo = deque([LAST])
    to = {LAST: T}
    while todo:
        u = todo.popleft()
        for v in peers(u):
            if v in region and v not in used and v not in to:
                to[v] = u
                todo.append(v)
    while path[-1] != T:
        path.append(to[path[-1]])
    assert path[-2:] == [LAST, T]
    return path


def delta(before, after):
    assert all(after.get(k, "").startswith(t) for k, t in before.items())
    return {
        k: t[len(before.get(k, "")) :]
        for k, t in after.items()
        if t != before.get(k, "")
    }


def offer(bank, whom, *, must_pay=False):
    attempt = np.array([whom], dtype=np.int32)
    view = View(*(getattr(bank, f).ctypes.data for f in FIELDS))
    verdict = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        attempt.ctypes.data,
        1,
    )
    assert verdict == 0 if must_pay else verdict in (0, 8)


def wall(bank, loc, extra=0):
    probe = reserve(bank, {loc(W): extra + 3})
    prior = words(probe)
    if extra:
        admit(probe, {loc(W): extra}, limit=0)
    for _ in range(3):
        offer(probe, loc(W))
    now = words(probe)
    stages = [delta(prior, now)]
    for _ in range(3):
        admit(probe, {loc(W): 1}, limit=0)
        offer(probe, loc(W), must_pay=True)
        later = words(probe)
        stages.append(delta(now, later))
        now = later
    return stages


def capture(bank, loc, dose):
    before = words(bank)
    extra = {loc(T): dose, loc(185): 1}
    trial = reserve(bank, extra)
    admit(trial, {loc(T): dose}, limit=0)
    while not trial.settled and not trial.credit[loc(162)]:
        trial.advance(limit=1)
    assert not trial.debit[loc(185)]
    admit(trial, {loc(185): 1}, limit=0)
    offer(trial, loc(185), must_pay=True)
    return delta(before, words(trial))


def take(width, i, balanced, signal):
    mesh, loc = front_opening(width)
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    track = plan(i, balanced)
    initial = {}
    for u, v in zip(track, track[1:]):
        if u not in initial:
            initial[u] = peers(u).index(v)
    for u, k in initial.items():
        hand[loc(u)] = k
    stock[loc(T)] = stock[loc(162)] = 0
    for u, v in ((T, 167), (167, 162), (185, 162)):
        hand[loc(u)] = peers(u).index(v)
    cold = Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not mesh.mask.any()
    cuts = {"0": wall(cold, loc)}
    unit = {loc(track[0]): int(signal)}
    bank = reserve(cold, unit)
    admit(bank, unit, limit=0)
    if signal:
        for n in (1, 2, 3):
            while bank.debit[loc(W)] < n:
                assert not bank.settled
                bank.advance(limit=1)
            cuts[str(n)] = wall(bank, loc)
    bank.advance()
    assert (
        bank.settled
        and bank.credit[loc(T)] == int(signal)
        and not bank.stock[mesh.sink]
    )
    return dict(
        science=words(bank),
        wall=cuts,
        after=wall(bank, loc),
        loaded=wall(bank, loc, 1),
        prices={str(n): capture(bank, loc, n) for n in (0, 1, 2)},
    )


def build(width):
    cases, sites = {}, set()
    for i in range(3):
        for balanced in (False, True):
            for on in (False, True):
                key = f"{i}/{int(balanced)}/{int(on)}"
                row = cases[key] = take(width, i, balanced, on)
                for chunk in [
                    row["science"],
                    *row["prices"].values(),
                    *row["loaded"],
                    *row["after"],
                    *(c for parts in row["wall"].values() for c in parts),
                ]:
                    sites.update(chunk)
    return dict(cases=cases, rosters={s: peers(int(s)) for s in sites})


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = build(15)
    assert data == build(16)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    p = HERE / "books.json.gz"
    if "--record" in sys.argv and not p.exists():
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(
        "Twelve matched cavity and dark runs, including all disposable wall probes and capture prices."
    )
