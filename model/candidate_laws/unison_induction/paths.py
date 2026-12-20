"""An independent packet calculation for the controlled Level 0 releases.

No mesh, masked phase calculation, hand dynamics implementation, seed
or simulation state enters the second prediction. Use full matrix
products and enumerate paths in the measured service order.
"""

import numpy as np
from ..chime import ports, delivery
from ..unison import observer


def dagger(v):
    return v.conj().swapaxes(-1, -2)


def determinant(a, q):
    if q == -1:
        a = a[..., 3:, 3:]
    elif q == 1:
        a = a[..., :3, :3]
    return np.linalg.det(a)


def cycle(routes, i, j, v):
    old = i
    path = [i, j]
    while True:
        (t,) = [k for k in routes[path[-1]] if k != old and k in v]
        old = path[-1]
        path.append(t)
        if t == i:
            return list(zip(path[:-1], path[1:], strict=True))


def phases(faces, edges, z, gain, q):
    # All five links around each corner enter directly, with the
    # differentiated comparison traversed in the forward direction.
    labels = [0, 1, 0, 2, 1, 2, 1, 3, 0, 3, 2, 3]
    ends = [sorted(set(faces[i]) & set(faces[j])) for i, j in edges]
    axes = [(None, 0, 1, 5)[labels[a] ^ labels[b]] for a, b in ends]
    w, v = np.linalg.eigh(ports.H[axes])
    R = (v * np.exp(1j * z[..., None] * w)[..., None, :]) @ dagger(v)
    links = R[:, 0]
    E = np.zeros_like(links)
    Y = 1j * np.diag([1 / 3] * 3 + [-1 / 2] * 2)
    routes = {i: set() for i in range(len(faces))}
    for a, b in edges:
        routes[a].add(b)
        routes[b].add(a)
    around = [{i for i, f in enumerate(faces) if j in f} for j in range(12)]
    rings = [
        cycle(routes, i, j, around[vtx])
        for (i, j), pair in zip(edges, ends, strict=True)
        for vtx in pair
    ]
    lookup = {(i, j): k for k, (i, j) in enumerate(edges)}
    rays = [determinant(links, q)]
    centers = []
    for t in range(z.shape[1] - 1):
        field = np.zeros_like(links)
        for k, r in enumerate(rings):
            product = np.eye(5)
            for i, j in r:
                a = links[:, lookup[min(i, j), max(i, j)]]
                product = (a if i < j else dagger(a)) @ product
            field[:, k // 2] += (product - dagger(product)) * 3 / len(r)
        field -= np.eye(5) * np.trace(field, axis1=-2, axis2=-1)[..., None, None] / 5
        E += Y * gain[t][..., None, None] - field / 3
        centers.append(np.trace(E[..., :3, :3], axis1=-2, axis2=-1).imag)
        w, v = np.linalg.eigh(-1j * E)
        links = links @ ((v * np.exp(1j * w / 3)[..., None, :]) @ dagger(v))
        rays.append(determinant(links, q))
    return determinant(R, q), rays, centers


def branches(arm, groups):
    faces, edges, orders, words, lo, hi, close = groups
    q = 1 if arm == "plus" else 0 if arm == "neutral" else -1
    gain = []
    scripts = []
    for t, grid in enumerate(orders):
        slots = np.zeros(len(faces), int)
        flux = np.zeros(len(edges))
        actions = []
        for _ in edges:
            k = next(
                k
                for k, (i, j) in enumerate(edges)
                if slots[i] < 3 and slots[j] < 3 and grid[i, slots[i]] == j and grid[j, slots[j]] == i
            )
            i, j = edges[k]
            a = int(words[t, i, slots[i]])
            actions.append((k, i, j, a // 27, a // 9 % 3, a // 3 % 3))
            slots[[i, j]] += 1
            flux[k] = a // 3 % 3 - a // 27
        assert np.all(slots == 3)
        scripts.append(actions)
        gain.append(flux)
    scripts.append([(edges.index((0, 6)), 0, 6, 2, 2, 2)])
    z = (lo - hi) / (2 * np.sqrt(3.0))
    R, U, centers = phases(faces, edges, z, gain, q)
    # A branch is a position, the full integer vector, a decoherence
    # label for the control and a complex vector over independent runs.
    wave = [(0, np.zeros(len(edges), int), 0, np.ones(len(lo), complex))]
    w = np.array([0.0, 1.0, 1.0, (3 + np.sqrt(5)) / 2, (3 + np.sqrt(5)) / 2])
    free = 1.0 if arm == "idle" else determinant(np.diag(np.exp(-1j * w * np.pi / 6)), q)
    for t, actions in enumerate(scripts):
        for k, i, j, a, b, out in actions:
            fresh = []
            for pos, J, tag, amp in wave:
                if pos not in (i, j):
                    fresh.append((pos, J, tag, amp))
                    continue
                sign = 1 if pos == i else -1
                assert (a if pos == i else b) == 2
                amp = amp * R[:, t, k] ** sign
                if out == a:
                    amp *= free
                if a == b or out != a:
                    copy = J.copy()
                    copy[k] -= sign * q
                    assert np.max(abs(copy)) <= 1
                    carried = amp * U[t][:, k] ** sign
                    if a == b:
                        fresh.append((pos, J, tag, amp / np.sqrt(2.0)))
                        carried *= 1j / np.sqrt(2.0)
                    fresh.append((j + i - pos, copy, tag, carried))
                else:
                    fresh.append((pos, J, tag, amp))
            wave = fresh
        if t == len(centers):
            break
        assert len(wave) == 2
        updated = []
        for pos, J, tag, amp in wave:
            expected = centers[t] + J
            # The controller swaps opening polarities. The symmetric
            # likelihood retains both original Gaussian terms.
            power = (
                (expected - close[:, t]) ** 2 / 12
                + ((expected - lo[:, t + 1]) ** 2 + (expected - hi[:, t + 1]) ** 2) / 24
            ).sum(1)
            amp = amp * np.exp(1j * (J @ J) / 6 - power)
            updated.append((pos, J, pos if arm == "erased" else tag, amp))
        wave = updated
    merged = {}
    for pos, J, tag, amp in wave:
        key = pos, tuple(J), tag
        merged[key] = merged.get(key, 0.0) + amp
    ans = {i: sum(abs(a) ** 2 for (j, _, _), a in merged.items() if i == j) for i in (0, 6)}
    return ans[6] / (ans[0] + ans[6])


def prefixes(samples, t):
    prior = []
    for sample in samples:
        inbox, _ = delivery.receive(sample[0], list(observer.packets(*sample)), 6)
        packets = sorted(inbox, key=lambda p: p["home"])
        if not prior:
            faces = [p["face"] for p in packets]
            edges = [(p["home"], j) for p in packets for j in p["neighbors"] if p["home"] < j]
            slots = [(i, packets[i]["neighbors"].index(j)) for i, j in edges]
        visits = np.array([p["lab"][:t, :3] for p in packets]).transpose(1, 0, 2)
        words = np.array([p["codes"][: 3 * t] for p in packets]).reshape(20, t, 3).transpose(1, 0, 2)
        if prior:
            assert np.array_equal(visits, oldorders) and np.array_equal(words, oldwords)
        oldorders, oldwords = visits, words
        prior.append(
            [
                np.stack([packets[i][col][:size, k] for i, k in slots], axis=1)
                for col, size in [("lo", t + 1), ("hi", t + 1), ("close", t)]
            ]
        )
    return faces, edges, oldorders, oldwords, *(np.array(x) for x in zip(*prior, strict=True))


def check(arm, arrivals, delay, probabilities):
    """Compare two predictions on the same prefixes without using deposit answers."""
    observed = branches(arm, prefixes(arrivals, delay))
    return float(np.max(np.abs(observed - np.asarray(probabilities))))
