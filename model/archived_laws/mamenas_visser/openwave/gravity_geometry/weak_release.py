"""First-event expansion of the observer's finite weak-source response."""

from collections import deque
import math
import numpy as np
from scipy.stats import beta
from common import result
from overlap import TURN
from model.candidate_laws.mamenas_visser import candidate as law

EDGES = tuple(law.LABELLING)
ROT = {e: law.seam_kraus(e, math.sqrt(2))[0][:3, :3].real for e in EDGES}
X, Z = np.eye(3)[[0, 2]]
CUTS = (1, 2, 4)
MASSES = (0.0, 1 / 8, 1 / 4)
STRATUM = 3072
DIRECT = 32768
RISK = 0.01 / (2 * (3 * 20 * len(CUTS) * 3 + len(CUTS) * 3 + 2))


def shells():
    dist = {0: 0}
    queue = deque([0])
    while queue:
        a = queue.popleft()
        for p, q in EDGES:
            if a not in (p, q):
                continue
            b = q if a == p else p
            if b not in dist:
                dist[b] = dist[a] + 1
                queue.append(b)
    return [np.array([i for i in range(12) if dist[i] == r]) for r in (1, 2, 3)]


SHELL = shells()


def ci(yes, size):
    return np.array(
        [
            0.0 if yes == 0 else beta.ppf(RISK / 2, yes, size - yes + 1),
            1.0 if yes == size else beta.ppf(1 - RISK / 2, yes + 1, size - yes),
        ]
    )


def schedule(reverse):
    return [
        e
        for t in range(4)
        for e in (reversed(EDGES) if (t + int(reverse)) % 2 else EDGES)
    ]


def ensemble(m, order, forced, size, rng):
    """Until the first active source booking every continuing stock is unchanged."""
    stock = np.broadcast_to(X, (size, 12, 3)).copy()
    aux = np.broadcast_to(Z, (size, 3)).copy()
    counts = {}
    for i, (a, b) in enumerate(order):
        if forced is not None and i < forced:
            continue
        pa, pb = stock[:, a], stock[:, b]
        gram = np.einsum("ij,ij->i", pa, pb) ** 2
        if 0 in (a, b):
            other = pb if a == 0 else pa
            gram = (1 - m) * gram + m * np.einsum("ij,ij->i", aux, other) ** 2
        # Every non-source partner is pure, hence its self-SWAP sign is always plus.
        active = (
            np.ones(size, dtype=bool)
            if i == forced
            else rng.random(size) < np.clip((1 - gram) / 2, 0, 1)
        )
        if np.any(active):
            r = ROT[a, b]
            stock[active, a] = pa[active] @ r.T
            stock[active, b] = pb[active] @ r.T
            if 0 in (a, b):
                aux[active] = aux[active] @ r.T
        cut, within = divmod(i + 1, len(EDGES))
        if not within and cut in CUTS:
            readings = []
            for shell in SHELL:
                receivers = rng.choice(shell, size=size)
                yes = rng.random(size) < 1 - stock[np.arange(size), receivers, 0] ** 2
                readings.append(int(yes.sum()))
            counts[cut] = readings
    return counts


def run():
    rng = np.random.default_rng(260011)
    np.testing.assert_allclose(TURN[0], ROT[0, 1])
    assert sorted(map(len, SHELL)) == [1, 5, 5]
    panels = []
    for rev in (False, True):
        order = schedule(rev)
        firsts = [j for j, e in enumerate(order) if 0 in e]
        ordinary = ensemble(1 / 4, order, None, DIRECT, rng)
        blank = ensemble(0, order, None, 1024, rng)
        assert not any(sum(c) for c in blank.values())
        for m in MASSES:
            strata = [ensemble(m, order, idx, STRATUM, rng) for idx in firsts]
            cuts = []
            for cut in CUTS:
                jn = sum(i < len(EDGES) * cut for i in firsts)
                weights = 0.5 * (1 - m / 2) ** np.arange(jn)
                counts = np.array([s[cut] for s in strata[:jn]])
                bounds = np.array([[ci(c, STRATUM) for c in row] for row in counts])
                slope = weights @ counts / STRATUM
                band = np.einsum("j,jsk->sk", weights, bounds)
                row = dict(
                    sweeps=cut,
                    first_source_opportunities=jn,
                    stratum_counts=counts.tolist(),
                    polarization_response_per_source_probability=slope.tolist(),
                    familywise_99=band.tolist(),
                )
                if m:
                    row["any_first_activation_probability"] = -math.expm1(
                        jn * math.log1p(-m / 2)
                    )
                if m == 1 / 4:
                    check = np.stack([ci(c, DIRECT) for c in ordinary[cut]])
                    assert np.all(check[:, 0] <= m * band[:, 1]) and np.all(
                        check[:, 1] >= m * band[:, 0]
                    )
                    row.update(
                        independent_unconditioned_counts=ordinary[cut],
                        independent_unconditioned_intervals=check.tolist(),
                    )
                # A single scale in r^-2 must lie in every one of these intervals.
                scaled = band * np.arange(1, 4)[:, None] ** 2
                row["common_r_squared_response_interval"] = [
                    float(scaled[:, 0].max()),
                    float(scaled[:, 1].min()),
                ]
                cuts.append(row)
            panels.append(dict(reverse_first=rev, source_z_probability=m, cuts=cuts))
    mass_read = []
    for m in MASSES:
        size = 2**20
        yes = rng.binomial(size, m)
        mass_read.append(
            dict(prepared=m, yes=int(yes), reads=size, interval=ci(yes, size).tolist())
        )
    return dict(
        seed=260011,
        shell_ports=[s.tolist() for s in SHELL],
        trials_per_first=STRATUM,
        independent_unconditioned_screens=DIRECT,
        source_read=mass_read,
        arms=panels,
    )


if __name__ == "__main__":
    result("weak-release", run())
