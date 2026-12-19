"""Independent sign forecasts from the delivered appointment words and contrasts."""

import numpy as np
from scipy.special import dawsn

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_weave.law import PLUS, TEST, setup


def _tick(factor):
    # Use the fixed triplet axis and two rotating subspaces directly.
    axis = np.outer(ports.N[1], ports.N[1])
    z = -1j * np.pi * factor / 6
    step = np.zeros((5, 5), complex)
    step[:3, :3] = axis + np.exp(z) * (np.eye(3) - axis)
    step[3:, 3:] = np.exp(z * (3 + np.sqrt(5)) / 2) * np.eye(2)
    return step


def _average(rho, axis, direction):
    """Integrate the three projector sectors for a signed half-normal angle."""
    p, q = ports.P[axis], ports.Q[axis]
    sectors = (q, np.eye(5) - q - p, p)
    result = np.zeros_like(rho)
    for i, a in enumerate(sectors):
        for j, b in enumerate(sectors):
            d = direction * (i - j)
            # E exp(i d |Z|), Z a standard normal, via Dawson's integral.
            c = np.exp(-d * d / 2) + 2j * dawsn(d / np.sqrt(2)) / np.sqrt(np.pi)
            result += c * (a @ rho @ b)
    return result


def _paths(ends, lab, words):
    """Walk every incoming discrepancy independently through a single write.

    Count a neutral tail after cancellation in the exposure multiplicity.
    Its swaps still carry the hand, but never slow its clock.
    """
    lo, hi = ends.T
    left = (lab[lo] == hi[:, None]).argmax(axis=1)
    right = (lab[hi] == lo[:, None]).argmax(axis=1)
    lookup = np.full(lab.shape, -1, int)
    lookup[lo, left] = lookup[hi, right] = np.arange(len(ends))
    if (lookup < 0).any():
        raise ValueError("missing contact")
    a, b, x, y = (words // m % 3 for m in (27, 9, 3, 1))
    if not np.array_equal(words[hi, right], (27 * b + 9 * a + 3 * y + x)[lo, left]):
        raise ValueError("endpoint disagreement")
    gain = (b - y)[lo, left]
    if not np.array_equal(gain, (x - a)[lo, left]):
        raise ValueError("inconsistent transfer")
    uses = np.zeros(len(ends), int)
    paths = {}
    for start in np.flatnonzero(a[:, 0] != 1):
        site, slot = int(start), 0
        calls = []
        live = True
        while slot < 3:
            edge = int(lookup[site, slot])
            other = int(lab[site, slot])
            u, v = a[site, slot], b[site, slot]
            if u != (a[start, 0] if live else 1):
                raise ValueError("lost opening discrepancy")
            single = live and v == 1
            swap = bool(u != x[site, slot] and u + v in (1, 3))
            calls.append((edge, site, other, single, swap))
            uses[edge] += 1
            if abs(u - v) == 2:
                live = False
            if swap:
                slot = int(right[edge] if site < other else left[edge])
                site = other
            slot += 1
        paths[start] = calls, site, live
    return paths, uses, gain


def forecast(info, tape, rows, omit_edges=None):
    """Return four positive-sign probabilities per release, without hand outcomes."""
    if "seed" in info:
        raise ValueError("unfiltered delivery")
    if omit_edges is not None and (
        omit_edges.dtype != bool or omit_edges.shape != tape["lo"].shape
    ):
        raise ValueError("expected one omission flag per opening")
    if not rows:
        return []
    last = max(r["t"] for r in rows)
    if not 1 <= last <= info["passes"]:
        raise ValueError("release outside delivered window")
    mesh = connection.Mesh(info)
    axes = setup(info)[-1]
    codes = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    tick = _tick(1)
    moving = np.stack([tick, np.eye(5), _tick(np.sqrt(3) / 2), tick])
    names = ("p", "stopped", "half", "hidden")
    states = np.tile(np.outer(PLUS, PLUS.conj()), (len(rows), 4, 1, 1))
    sites = [r["origin"] for r in rows]
    local = [set(info["neighbors"][r["j"]]) | {r["j"]} for r in rows]
    movement = [[] for _ in rows]
    markers = [[] for _ in rows]
    results = [None] * len(rows)
    h = ports.H[axes]
    square = h @ h
    for t in range(1, last + 1):
        words = codes[:, t - 1].astype(int)
        paths, uses, gain = _paths(mesh.ends, tape["lab"][t - 1], words)
        theta = np.sqrt(connection.S) * (tape["lo"][t - 1] - tape["hi"][t - 1]) / 2
        z = theta[:, None, None]
        if t == 1:
            c = np.expm1(1j * z)
            link = np.eye(5) + c * ports.P[axes] + c.conj() * ports.Q[axes]
            electric = np.zeros_like(link)
        turn = np.eye(5) + 1j * np.sin(z) * h + (np.cos(z) - 1) * square
        for k, row in enumerate(rows):
            if results[k] is not None:
                continue
            if words[sites[k], 0] // 27 != 1 + row["q"]:
                raise ValueError("wrong incoming load")
            calls, sites[k], live = paths[sites[k]]
            if live != (t < row["t"]):
                raise ValueError("wrong cancellation label")
            moves = any(single and swap for _, _, _, single, swap in calls)
            if moves:
                movement[k].append(t)
            free = moving if moves else tick
            rho = free @ states[k] @ connection.adj(free)
            for e, i, j, single, swap in calls:
                gate = turn[e] if i < j else connection.adj(turn[e])
                if (
                    live
                    and t > 1
                    and single
                    and uses[e] == 1
                    and i not in local[k]
                    and j not in local[k]
                ):
                    markers[k].append((t, e))
                    sign = np.sign(theta[e]) * (1 if i < j else -1)
                    rho[3] = _average(rho[3], axes[e], sign)
                    rho[:3] = gate @ rho[:3] @ connection.adj(gate)
                else:
                    rho = gate @ rho @ connection.adj(gate)
                if swap:
                    cross = link[e] if i < j else connection.adj(link[e])
                    rho = cross @ rho @ connection.adj(cross)
            states[k] = rho
            if not live:
                if sites[k] != row["j"] or movement[k] != row["movement"]:
                    raise ValueError("different release or movement labels")
                if markers[k] != list(map(tuple, row["markers"])):
                    raise ValueError("different remote contacts")
                detector = TEST[sites[k] % 2]
                p = detector.conj() @ rho @ detector
                np.testing.assert_allclose(
                    rho.trace(axis1=1, axis2=2), 1, rtol=0, atol=1e-9
                )
                if np.max(abs(p.imag)) > 1e-10 or not np.all(
                    (0 <= p.real) & (p.real <= 1)
                ):
                    raise ArithmeticError("invalid probability")
                results[k] = dict(zip(names, map(float, p.real), strict=True))
        if t < last:
            if omit_edges is not None:
                gain = np.where(omit_edges[t - 1], 0, gain)
            link, electric = mesh.step(link, electric, gain)
    if any(r is None for r in results):
        raise ValueError("missing release")
    return results
