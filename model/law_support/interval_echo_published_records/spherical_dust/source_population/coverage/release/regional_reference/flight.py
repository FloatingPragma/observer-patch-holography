"""Trace the reference response and the native clock-action readout on the same released matter."""

import argparse
from collections import deque
from math import pi
import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from .. import transport as tr
from . import reference as ref

SHOTS = 2**48


def cuts(car, digits):
    a, b = [w[0] for w in digits]
    owners = {a // 12, b // 12}
    exterior = tr.owner_distances(car)
    far = next(i for i in range(car.cells) if exterior[i] == 1)
    own = np.arange(car.n) // 12
    sites = {
        "left_port": np.arange(car.n) == a,
        "right_port": np.arange(car.n) == b,
        "seam": np.isin(np.arange(car.n), [a, b]),
        "exterior_owner": own == far,
    }
    for radius in range(int(exterior.max()) + 1):
        sites[f"shell_{radius}"] = exterior[own] <= radius
    assert {p // 12 for p in np.flatnonzero(sites["shell_0"])} == owners
    return sites


def local_pulses(k):
    h0, h1 = law.local_term_parts()
    i = [law.SRC.index((2, 0)), law.SRC.index((0, 2))]
    times = (pi / (4 * k), pi) if k else (pi,)
    return [(t, expm(-1j * t * (h0 + k * h1))[np.ix_(i, i)] - np.eye(2)) for t in times]


def native_pointers(car, sec, wave, k, pulses):
    """Compute the actual dark-port norm after one native contact pulse in a Ramsey arm."""
    edges = np.array(car.seams)
    P = abs(wave) ** 2
    occ = np.bincount(sec.aa, P, minlength=car.n) + np.bincount(
        sec.bb, P, minlength=car.n
    )
    joint = P[sec.seam_states]
    amp = np.zeros((car.n, car.n), dtype=complex)
    amp[sec.aa, sec.bb] = amp[sec.bb, sec.aa] = wave
    even = np.empty(len(edges))
    odd = np.empty_like(even)
    dark = np.zeros((len(pulses), len(edges)))
    for j in range(0, len(edges), 48):
        sl = slice(j, j + 48)
        u, v = edges[sl].T
        left, right = amp[u], amp[v]
        idx = np.arange(len(u))
        left[idx, v] = 0
        right[idx, u] = 0
        even[sl] = 0.5 * np.sum(abs(left + right) ** 2, axis=1)
        odd[sl] = 0.5 * np.sum(abs(left - right) ** 2, axis=1)
        for a, (_, U) in enumerate(pulses):
            out_left = U[0, 0] * left + U[0, 1] * right
            out_right = U[1, 0] * left + U[1, 1] * right
            dark[a, sl] = 0.25 * (
                np.sum(abs(out_left) ** 2, axis=1) + np.sum(abs(out_right) ** 2, axis=1)
            )
    u, v = edges.T
    np.testing.assert_allclose(
        even + odd, occ[u] + occ[v] - 2 * joint, atol=2e-13, rtol=0
    )
    private = np.array(
        [abs(np.exp(-1j * t * 4 * k) - 1) ** 2 / 4 * occ for t, _ in pulses]
    )
    return P, occ, joint, even, odd, dark, private


def layout(car, sec, mask):
    e = np.array(car.seams)
    u, v = e.T
    inside = mask[u] & mask[v]
    crossing = mask[u] ^ mask[v]
    wc = inside.astype(float) + crossing / 2
    priv = (6 - car.degree) * mask
    M = int((~mask).sum())
    bd = np.bincount(np.r_[u[crossing], v[crossing]], minlength=car.n)
    aa, bb = sec.aa, sec.bb
    k = mask[aa].astype(int) + mask[bb]
    b = 2 - k
    ci = (bd * mask)[aa] + (bd * mask)[bb]
    co = (bd * ~mask)[aa] + (bd * ~mask)[bb]
    bond = sec.adjacent & (k == 1)
    code = ((b * 13 + ci) * 13 + co) * 2 + bond
    valid = np.unique(code)
    return dict(
        M=M,
        wc=wc,
        priv=priv,
        inside=inside,
        crossing=crossing,
        code=code,
        valid=valid,
        b=b,
        cut_in=ci,
        total_degree_out=int(car.degree[~mask].sum()),
        outside_bonds=int(np.sum(~inside & ~crossing)),
        mask=mask,
        bd=bd,
        edges=e,
    )


def probabilities(p):
    p = np.asarray(p, float)
    assert p.min() > -3e-11 and abs(p.sum() - 1) < 2e-10
    p = np.maximum(p, 0)
    return p / p.sum()


def measure_cut(car, sec, L, pointers, k, pulses):
    P, occ, joint, even, odd, dark, private = pointers
    inside, cross, mask = L["inside"], L["crossing"], L["mask"]
    u, v = L["edges"].T
    M = L["M"]
    b = L["b"]
    occ_new = occ.copy()
    joint_new = joint.copy()
    if M:
        one = (b == 1) * P
        alone = np.bincount(sec.aa, one, minlength=car.n) + np.bincount(
            sec.bb, one, minlength=car.n
        )
        occ_new[~mask] = P @ b / M
        joint_new[cross] = alone[np.where(mask[u[cross]], u[cross], v[cross])] / M
        if M > 1:
            joint_new[~inside & ~cross] = (P @ (b * (b - 1))) / (M * (M - 1))
    unequal = occ_new[u] + occ_new[v] - 2 * joint_new
    # Replacing the outside by a fresh sharp uniform completion erases every
    # exterior exchange coherence. Internal parity probabilities are undisturbed.
    even_new = np.where(inside, even, unequal / 2)
    odd_new = np.where(inside, odd, unequal / 2)
    all_private = 6 - car.degree
    full = len(u) + int(all_private.sum())
    even_total = even_new.sum() + all_private @ occ_new
    recovered = probabilities(
        [
            1 - (even_total + odd_new.sum()) / full,
            even_total / full,
            odd_new.sum() / full,
        ]
    )
    C = L["wc"].sum() + L["priv"].sum()
    darks = (dark @ L["wc"] + private @ L["priv"]) / C
    assert min(darks) > -2e-12 and max(darks) < 1 + 2e-12
    h = probabilities(
        np.bincount(L["code"], P, minlength=int(L["valid"][-1]) + 1)[L["valid"]]
    )
    size = int(cross.sum())
    return h, recovered, (odd[cross].sum() / size if size else 0), np.clip(darks, 0, 1)


def source_weights():
    # Native emitter and stopping-clock weights are checked in reference.run().
    from ..ordinary_probes.measure import source_process

    source, _ = source_process()
    a = source["sparse"]
    b = a[[1, 0, 3, 2]]
    return dict(zip(tr.WORDS, np.eye(4), strict=True)) | {
        "dense": source["dense"],
        "facing": a,
        "reversed": b,
        "blind": (a + b) / 2,
    }


def banks(car, k, L, tables, weights, rng):
    h, en, odd, dark = map(np.array, zip(*tables, strict=True))
    readings = {}
    for name, w in weights.items():
        if isinstance(name, tuple):
            name = "".join(map(str, name))
        readings[name] = dict(
            loads=rng.multinomial(SHOTS, probabilities(w @ h)).tolist(),
            recovered=rng.multinomial(SHOTS, probabilities(w @ en)).tolist(),
            crossing_odd=int(rng.binomial(SHOTS, np.clip(w @ odd, 0, 1))),
            lapse_dark=rng.binomial(SHOTS, np.clip(w @ dark, 0, 1)).tolist(),
        )
    return dict(
        outside=L["M"],
        exterior_degree=L["total_degree_out"],
        exterior_edges=L["outside_bonds"],
        contacts=float(L["wc"].sum() + L["priv"].sum()),
        crossings=int(L["crossing"].sum()),
        support=L["valid"].tolist(),
        readings=readings,
    )


def route(car, start, allowed, end):
    parent = {start: None}
    queue = deque([start])
    while queue:
        v = queue.popleft()
        if end(v):
            path = [v]
            while parent[v] is not None:
                v = parent[v]
                path.append(v)
            return path[::-1]
        for nxt in sorted(car.neighbours[v]):
            if nxt not in parent and allowed(nxt):
                parent[nxt] = v
                queue.append(nxt)
    raise ValueError("No enrolled pulse path")


def prepare_exchange(car, sec, u, x, spectator):
    """Split a sharp double, phase one arm at a private contact and deliver it.

    The service clock uses cost eight for every preparation. The independent
    free-flight law and the lapse meter use the panel's declared cost.
    """
    h0, h1 = law.local_term_parts()
    pair = [law.SRC.index(t) for t in ((2, 0), (0, 2))]

    def gate(t):
        U = expm(-1j * t * (h0 + 8 * h1))
        np.testing.assert_allclose(np.delete(U[:, pair], pair, axis=0), 0, atol=3e-13)
        return U[np.ix_(pair, pair)]

    split, swap = gate(pi / 2), gate(pi)
    path = route(car, u, lambda i: i != spectator, lambda i: i == x)
    arm = path[1]
    timer = route(
        car, arm, lambda i: i not in (u, spectator), lambda i: car.degree[i] < 6
    )

    def along(sites, w):
        for a, b in zip(sites, sites[1:]):
            w[[a, b]] = swap @ w[[a, b]]

    waves = np.zeros((sec.P, 2), complex)
    for j, wait in enumerate((pi / 64, 3 * pi / 64)):
        w = np.zeros(car.n, complex)
        w[[u, arm]] = split[:, 0]
        along(timer, w)
        w[timer[-1]] *= np.exp(-1j * 32 * wait)
        along(timer[::-1], w)
        along(path[1:], w)
        np.testing.assert_allclose(2 * w[x] * w[u].conjugate(), (-1) ** j, atol=5e-13)
        np.testing.assert_allclose(
            sum(abs(w[p]) ** 2 for p in range(car.n) if p not in (u, x)), 0, atol=1e-24
        )
        for p in (u, x):
            waves[sec.index(p, spectator), j] = w[p]
    return waves, dict(delivery=path, timer=timer, spectator=spectator, service_cost=8)


def board(level, k, times, weights):
    car = tr.federation(level)
    sec = tr.PairSector(car)
    digits, starts, v = tr.launch(car, sec)
    psi, offset, order = tr.propagate(sec.hamiltonian(4 * k), v, k, 6, times)
    regions = {name: layout(car, sec, mask) for name, mask in cuts(car, digits).items()}
    pulses = local_pulses(k)
    by_time = {}

    def survey(waves, weights, seed):
        ptr = [native_pointers(car, sec, psi, k, pulses) for psi in waves.T]
        rng = np.random.default_rng(seed)
        return {
            name: banks(
                car,
                k,
                region,
                [measure_cut(car, sec, region, f, k, pulses) for f in ptr],
                weights,
                rng,
            )
            for name, region in regions.items()
        }

    for t, w in psi.items():
        by_time[str(t)] = survey(w, weights, 191201 + car.n * 91 + k * 537 + int(t))
    # A held coherent ordinary probe has the same two port counts under both
    # preparations. Local phase gates prepare its sign on a sharp, spectator-filled word.
    u, v = car.external[0]
    spectator = next(i for i in range(car.n) if i // 12 not in (u // 12, v // 12))
    distant = next(
        i
        for i in range(car.n)
        if i != u
        and i != spectator
        and car.degree[i] == car.degree[u]
        and i not in car.neighbours[u]
    )
    controls = {}
    for name, x in [("seam", v), ("separated", distant)]:
        C, preparation = prepare_exchange(car, sec, u, x, spectator)
        trial = survey(C, {"even": [1, 0], "odd": [0, 1]}, 191605 + car.n + k + x)
        controls[name] = dict(
            preparation=preparation,
            cuts={t: trial[t] for t in ("seam", "shell_0", list(regions)[-1])},
        )
    return dict(
        n=car.n,
        kappa=k,
        full_contacts=len(car.seams) + int(sum(6 - car.degree)),
        stencil_times=[t for t, _ in pulses],
        native_order=order,
        native_shift=offset,
        regions=list(regions),
        appointments=by_time,
        coherent=controls,
    )


def run():
    w = source_weights()
    return dict(
        schema=1,
        shots=SHOTS,
        comparison_budget=200000,
        confidence=0.99,
        panels={
            f"{20 * 4**level}/{k}": board(level, k, ts, w)
            for level, k, ts in (
                (1, 8, (0, 1, 4)),
                (0, 8, (0, 1, 4, 12)),
                (1, 0, (0, 1, 4)),
            )
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    data = run()
    ref.artifact("flight.json", data, a.write)
    print({k: len(v["regions"]) for k, v in data["panels"].items()})
