"""Paired native releases on a complete 20-cell sphere, read in graph shells."""

from collections import deque
from hashlib import sha256
import math
import numpy as np
from common import result
from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import federation

N = 768
SWEEPS = 8
SEED = 2601983
X = np.diag([1.0, 0, 0])
GEN = law.generators(*law.port_vectors())


def shell_distances(board):
    distance = np.full(board.n, -1, int)
    distance[0] = 0
    queue = deque([0])
    while queue:
        a = queue.popleft()
        for b in board.neighbours[a]:
            if distance[b] < 0:
                distance[b] = distance[a] + 1
                queue.append(b)
    return distance


def groups(board):
    homes = 12 * np.arange(board.cells)
    inside = [(p, q, homes + p, homes + q) for p, q in law.LABELLING]
    by_pair = {}
    for a, b in board.external:
        by_pair.setdefault((a % 12, b % 12), []).append((a, b))
    outside = []
    for (p, q), ends in sorted(by_pair.items()):
        a, b = np.array(ends).T
        outside.append((p, q, a, b))
    return inside, outside


def audit(gates):
    example = np.array([[0.5, 0.1, 0], [0.1, 0.25, 0], [0, 0, 0.25]])
    for (p, q), rs in gates.items():
        for sector in (0, 1):
            stock = np.zeros((6, 6))
            sl = slice(3 * sector, 3 * sector + 3)
            stock[sl, sl] = example
            unit = law.seam_unitary(law.seam_terms(GEN[p], GEN[q]), math.sqrt(2))
            np.testing.assert_allclose(
                law.channel(law.kraus(unit), stock)[sl, sl],
                rs[sector] @ example @ rs[sector].T,
                atol=2e-14,
            )


def simulate(arm, board, inside, outside, gates, dist, receivers, clock_ports):
    rng = np.random.default_rng(SEED)
    sector = np.zeros(board.n, int)
    sector[0] = int(arm in ("native", "observed", "pinch"))
    rho = np.broadcast_to(X, (N, board.n, 3, 3)).copy()
    if arm in ("same_sector", "same_sector_observed"):
        rho[:, 0] = np.diag([0.0, 1.0, 0.0])
    clock = np.zeros((N, board.n), np.uint16)
    rings = np.unique(dist)
    summary = []
    remote = sha256()
    first = np.full((N, len(receivers)), -1, dtype=int)
    first_cut = np.zeros_like(first)

    def service(item, internal):
        p, q, aa, bb = item
        a, b = rho[:, aa], rho[:, bb]
        paa = np.einsum("...ij,...ij->...", a, a)
        pbb = np.einsum("...ij,...ij->...", b, b)
        pab = np.einsum("...ij,...ij->...", a, b) * (sector[aa] == sector[bb])
        # Independent one-shot aa,bb,ab SWAP banks. A positive clipped contrast is sqrt(2).
        draws = rng.random((3, len(a), len(aa)))
        aa_neg = draws[0] < np.clip((1 - paa) / 2, 0, 1)
        bb_neg = draws[1] < np.clip((1 - pbb) / 2, 0, 1)
        ab_neg = draws[2] < np.clip((1 - pab) / 2, 0, 1)
        active = ab_neg & ~(aa_neg & bb_neg)
        if internal:
            clock[:, aa] += active
            clock[:, bb] += active
        if arm == "pinch" or not np.any(active):
            return
        runs, ids = np.nonzero(active)
        for address, old in ((aa, a), (bb, b)):
            dest = address[ids]
            r = gates[p, q][sector[dest]]
            rho[runs, dest] = r @ old[runs, ids] @ r.transpose(0, 2, 1)

    for t in range(SWEEPS):
        order = inside if t % 2 == 0 else reversed(inside)
        for s in order:
            service(s, True)
        if arm in ("observed", "same_sector_observed"):
            # Nonselective physical x-versus-perpendicular measurement on the source stock.
            rho[:, 0, 0, 1:] = 0
            rho[:, 0, 1:, 0] = 0
        for _ in range(4):
            for s in outside:
                service(s, False)
        clicks = rng.random((N, board.n)) < np.clip(1 - rho[:, :, 0, 0], 0, 1)
        remote.update(np.packbits(clicks[:, 1:]).tobytes())
        remote.update(clock[:, 1:].astype("<u2").tobytes())
        new = clicks[:, receivers] & (first == -1)
        first[new] = clock[:, clock_ports][new]
        first_cut[new] = t + 1
        trace = np.trace(rho, axis1=-2, axis2=-1)
        assert np.max(np.abs(trace - 1)) < 1e-12
        # Independent terminal labelled-sector readings with the complement kept.
        other = rng.random((N, board.n)) < np.clip(1 - trace, 0, 1)
        counters = []
        for radius in rings:
            mask = dist == radius
            counters.append(
                dict(
                    graph_radius=int(radius),
                    ports=int(mask.sum()),
                    yes=int(clicks[:, mask].sum()),
                    reads=int(N * mask.sum()),
                    active_internal_bookings=int(clock[:, mask].sum()),
                )
            )
        two_port = 2 * clicks[:, 0].astype(int) + clicks[:, 1].astype(int)
        summary.append(
            dict(
                sweep=t + 1,
                opposite_to_initial_sector=int(other.sum()),
                shells=counters,
                zero_one_port_pair=np.bincount(two_port, minlength=4)
                .reshape(2, 2)
                .tolist(),
            )
        )
    arrivals = []
    for j, det in enumerate(receivers):
        ticks = first[:, j]
        seen = ticks >= 0
        arrivals.append(
            dict(
                detector=det,
                clock_port=clock_ports[j],
                hits=int(seen.sum()),
                timeouts=int((~seen).sum()),
                ticks_at_hit=np.bincount(ticks[seen], minlength=1).tolist(),
                first_cut_histogram=np.bincount(
                    first_cut[:, j], minlength=SWEEPS + 1
                ).tolist(),
                local_clock_still_zero_at_timeout=int(
                    ((~seen) & (clock[:, clock_ports[j]] == 0)).sum()
                ),
            )
        )
    return summary, arrivals, remote.hexdigest()


def run():
    board = federation(0)
    dist = shell_distances(board)
    inside, outside = groups(board)
    gates = {}
    for p, q, *_ in inside + outside:
        w = law.seam_unitary(law.seam_terms(GEN[p], GEN[q]), math.sqrt(2))
        assert np.max(abs(w.imag)) < 1e-13
        gates[p, q] = np.stack([w[:3, :3].real, w[3:, 3:].real])
    audit(gates)
    stations = (0, 1, 2)

    def incoming(i, j):
        return next(b for a, b in board.external if a // 12 == i and b // 12 == j)

    receivers = [0, incoming(0, 1), incoming(1, 2)]
    gateway_ports = {v for pair in board.external for v in pair}
    clock_ports = [
        next(v for v in range(12 * c, 12 * c + 12) if v not in gateway_ports and v != 0)
        for c in stations
    ]
    runs = {}
    arrivals = {}
    hashes = {}
    for arm in (
        "blank",
        "native",
        "observed",
        "pinch",
        "same_sector",
        "same_sector_observed",
    ):
        runs[arm], arrivals[arm], hashes[arm] = simulate(
            arm, board, inside, outside, gates, dist, receivers, clock_ports
        )
    assert hashes["native"] == hashes["observed"]
    return dict(
        seed=SEED,
        independent_screens=N,
        runs=runs,
        first_pulse=arrivals,
        remote_polarization_and_internal_clock_sha256=hashes,
        source_port=0,
        per_shell_outcome="Yes is orthogonal-to-x polarization at end of sweep; time and radius here are service cuts and graph radii. Clock is the local cumulative count of nonzero internal bookings.",
        erasing_copy_readout="On independent detector stocks, deleting a recorded outcome changes none of the transition probabilities on the continuing material.",
    )


if __name__ == "__main__":
    result("release", run())
