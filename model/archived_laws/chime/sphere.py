"""Chime. Full triangulations, measured fair load comparisons and journal exchange."""

from __future__ import annotations

import base64
import hashlib
import zlib

import numpy as np


def sphere(level: int) -> np.ndarray:
    """Consistently oriented faces. The intrinsic metric divides each edge in half."""
    if level < 0:
        raise ValueError("level must be nonnegative")
    faces = [
        (0, 11, 5),
        (0, 5, 1),
        (0, 1, 7),
        (0, 7, 10),
        (0, 10, 11),
        (1, 5, 9),
        (5, 11, 4),
        (11, 10, 2),
        (10, 7, 6),
        (7, 1, 8),
        (3, 9, 4),
        (3, 4, 2),
        (3, 2, 6),
        (3, 6, 8),
        (3, 8, 9),
        (4, 9, 5),
        (2, 4, 11),
        (6, 2, 10),
        (8, 6, 7),
        (9, 8, 1),
    ]
    for _ in range(level):
        edges = {tuple(sorted((f[i], f[i - 1]))) for f in faces for i in range(3)}
        mid = {e: j for j, e in enumerate(sorted(edges), len(faces) // 2 + 2)}
        new = []
        for a, b, c in faces:
            x, y, z = (mid[tuple(sorted(e))] for e in [(a, b), (b, c), (c, a)])
            new.extend([(a, x, z), (b, y, x), (c, z, y), (x, y, z)])
        faces = new
    return np.asarray(faces, dtype=np.int64)


def adjacency(faces):
    sides = {
        (int(f[s]), int(f[(s + 1) % 3])): i
        for i, f in enumerate(faces)
        for s in range(3)
    }
    if len(sides) != 3 * len(faces):
        raise ValueError("duplicate directed side")
    return [[sides[f[(s + 1) % 3], f[s]] for s in range(3)] for f in faces]


def _layers(pairs, partners, reverse=False):
    """Earliest or latest disjoint batches in the same dependency order."""
    depth = [0] * len(partners)
    batches = {}
    indices = range(len(pairs))
    for i in reversed(indices) if reverse else indices:
        a, b = pairs[i]
        d = max(depth[a], depth[b])
        depth[a] = depth[b] = d + 1
        batches.setdefault(d, []).append(
            (i, a, b, partners[a].index(b), partners[b].index(a))
        )
    return [
        np.array(batches[d], dtype=np.int64).T for d in sorted(batches, reverse=reverse)
    ]


def _pass(loads, layers, coins):
    """A digit in base three for each end before and after, local end first."""
    codes = np.empty((len(loads), 3), dtype=np.uint8)
    for ids, u, v, us, vs in layers:
        a, b = loads[u], loads[v]
        total = a + b
        x = total // 2 + (total & coins[ids])
        y = total - x
        codes[u, us] = 27 * a + 9 * b + 3 * x + y
        codes[v, vs] = 27 * b + 9 * a + 3 * y + x
        loads[u], loads[v] = x, y
    return codes


def _flood(neighbors):
    """Exchange immutable, origin-addressed journals by reference, one hop/version."""
    n = len(neighbors)
    seen = [1 << i for i in range(n)]
    full = (1 << n) - 1
    arrivals = [[0, 0, None]]
    sizes = [1]
    version = 0
    # All homes read only the previous version. Slot order resolves simultaneous copies.
    while min(seen) != full:
        version += 1
        updated = []
        for i, row in enumerate(neighbors):
            entries = seen[i]
            for j in row:
                if i == 0:
                    additions = seen[j] & ~entries
                    while additions:
                        bit = additions & -additions
                        arrivals.append([bit.bit_length() - 1, version, j])
                        additions ^= bit
                entries |= seen[j]
            updated.append(entries)
        if seen == updated:
            raise ValueError("disconnected observers")
        seen = updated
        sizes.append(seen[0].bit_count())
    return {
        "complete_receivers": sum(x == full for x in seen),
        "latest_seal_version": version,
        "observer_0_arrivals": arrivals,
        "observer_0_sizes": sizes,
    }


def _consent(loads, links, bound):
    """Each origin sees a vacancy (1), a double (2), or neither (0)."""
    reports = (loads == 0).astype(np.uint8) | ((loads == 2).astype(np.uint8) << 1)
    left, right, third = links
    for _ in range(bound):
        reports = reports | reports[left] | reports[right] | reports[third]
    if np.any(reports != reports[0]):
        raise ArithmeticError("no agreement on a stopping flag")
    return int(reports[0])


def events(receipt, observer):
    """Return [count, partner, peer count, a, b, a', b', a'-a] at observer."""
    partners = receipt["partners"]
    raw = zlib.decompress(base64.b64decode(receipt["records"]))
    k = receipt["comparisons_per_observer"]
    result = []
    for idx, code in enumerate(raw[observer * k : (observer + 1) * k]):
        peer = partners[observer][idx % 3]
        peer_count = 3 * (idx // 3) + partners[peer].index(observer) + 1
        a, b, x, y = code // 27, code // 9 % 3, code // 3 % 3, code % 3
        result.append([idx + 1, peer, peer_count, a, b, x, y, x - a])
    return result


def _codes(receipt):
    raw = zlib.decompress(base64.b64decode(receipt["records"]))
    if hashlib.sha256(raw).hexdigest() != receipt["records_sha256"]:
        raise ValueError("changed comparison stream")
    return np.frombuffer(raw, dtype=np.uint8).reshape(len(receipt["faces"]), -1)


def last_pass_gain(receipt):
    """Local end load less opening load of each observer's final three comparisons."""
    codes = _codes(receipt)
    if not codes.size:
        return np.zeros(len(codes), dtype=np.int64)
    return (codes[:, -1] // 3 % 3).astype(np.int64) - codes[:, -3] // 27


def verify(receipt):
    """Audit local histories from the shared records, without replaying the random source."""
    codes = _codes(receipt)
    n, k = codes.shape
    peers = receipt["partners"]
    if k != receipt["comparisons_per_observer"] or k != 3 * receipt["passes"]:
        raise ValueError("wrong comparison count")
    neighbors = adjacency(receipt["faces"])
    if neighbors != receipt["neighbors"]:
        raise ValueError("wrong contact geometry")
    home = np.asarray(receipt["initial_loads"])
    if not k:
        if (
            home.min() == 0
            and home.max() == 2
            or home.tolist() != receipt["final_loads"]
        ):
            raise ValueError("invalid empty history")
        return
    if np.any(codes > 80):
        raise ValueError("bad pair code")
    a, b, x, y = (codes // m % 3 for m in (27, 9, 3, 1))
    if not (
        np.array_equal(home, a[:, 0])
        and np.array_equal(a[:, 1:], x[:, :-1])
        and np.array_equal(x[:, -1], receipt["final_loads"])
    ):
        raise ValueError("broken local history")
    if np.any(a + b != x + y) or np.any(np.maximum(x, y) - np.minimum(x, y) > 1):
        raise ValueError("unfair output support or load loss")
    ballots = receipt["ballots"]
    for i in range(n):
        if peers[i] != sorted(neighbors[i], key=ballots.__getitem__, reverse=True):
            raise ValueError("wrong local priorities")
    # A witness at each end records the reverse tuple on its own clock.
    for s in range(3):
        other = np.array([p[s] for p in peers])
        slot = np.array([peers[j].index(i) for i, j in enumerate(other)])
        mirror = codes.reshape(n, -1, 3)[other, :, slot]
        view = np.s_[:, s::3]
        if not np.array_equal(
            mirror, 27 * b[view] + 9 * a[view] + 3 * y[view] + x[view]
        ):
            raise ValueError("disagreeing witnesses")
    endpoints = x[:, 2::3]
    mixed = (endpoints.min(axis=0) == 0) & (endpoints.max(axis=0) == 2)
    if mixed[-1] or not mixed[:-1].all() or home.min() != 0 or home.max() != 2:
        raise ValueError("wrong stopping pass")
    if int(np.count_nonzero((a == 2) & (b == 0))) != receipt["strict_repairs"]:
        raise ValueError("wrong strict count")


def settle(level: int, seed: int) -> dict:
    """Record all comparisons through the first jointly certified minimum."""
    faces = sphere(level).tolist()
    n = len(faces)
    neighbors = adjacency(faces)
    generator = np.random.Generator(np.random.PCG64(seed))
    labels = generator.integers(7, size=n)
    home = np.array([0, 1, 1, 1, 1, 1, 2], dtype=np.uint8)[labels]
    ballots = generator.permutation(n).tolist()
    pairs = [(u, v) for u, row in enumerate(neighbors) for v in row if u < v]
    pairs.sort(
        key=lambda p: sorted((ballots[p[0]], ballots[p[1]]), reverse=True), reverse=True
    )
    partners = [[] for _ in range(n)]
    for u, v in pairs:
        partners[u].append(v)
        partners[v].append(u)
    early, late = (_layers(pairs, partners, reverse) for reverse in (False, True))
    actual, replay = home.copy(), home.copy()
    traces = []
    bound = _flood(neighbors)["latest_seal_version"]
    links = np.asarray(neighbors).T
    flags = [_consent(actual, links, bound)]
    while flags[-1] == 3:
        bits = generator.integers(2, size=len(pairs), dtype=np.uint8)
        codes = _pass(actual, early, bits)
        if not np.array_equal(codes, _pass(replay, late, bits)):
            raise ArithmeticError("conflicting local comparison records")
        traces.append(codes)
        flags.append(_consent(actual, links, bound))
    passes = len(traces)
    raw = np.concatenate(traces, axis=1).tobytes() if passes else b""
    digest = hashlib.sha256(raw).hexdigest()
    repairs = min(int(np.sum(home == 0)), int(np.sum(home == 2)))
    if (
        actual.sum() != home.sum()
        or int((home**2).sum()) - int((actual**2).sum()) != 2 * repairs
    ):
        raise ArithmeticError("failed settlement certificate")
    # Force the extra unit to stay with its original owner, irrespective of a fresh bit.
    frozen = home.copy()
    for a, b in pairs:
        if {int(frozen[a]), int(frozen[b])} == {0, 2}:
            frozen[a] = frozen[b] = 1
    result = {
        "level": level,
        "seed": seed,
        "faces": faces,
        "neighbors": neighbors,
        "ballots": ballots,
        "initial_loads": home.tolist(),
        "final_loads": actual.tolist(),
        "passes": passes,
        "strict_repairs": repairs,
        "comparisons_per_observer": passes * 3,
        "partners": partners,
        "records": base64.b64encode(zlib.compress(raw)).decode(),
        "records_sha256": digest,
        "schedules_checked": 2,
        "rescheduled_edges_per_pass": sum(
            int(a != b)
            for a, b in zip(
                np.concatenate([x[0] for x in early]),
                np.concatenate([x[0] for x in late]),
            )
        ),
        "stop_flags": flags,
        "flood": {**_flood(neighbors), "agreed_payload_sha256": digest},
        "control": {
            "rule": "odd unit stays",
            "stable_loads": frozen.tolist(),
            "unresolved_pairs": min(int(np.sum(frozen == 0)), int(np.sum(frozen == 2))),
        },
    }
    result["last_pass_gain"] = last_pass_gain(result).tolist()
    verify(result)
    return result
