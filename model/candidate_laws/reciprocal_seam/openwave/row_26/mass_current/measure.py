"""Measure neutral circulating energy and compare the actual three nested boundary fluxes."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....electric import CHARGE_THIRDS, swap_term

HERE = Path(__file__).resolve().parent
OW = HERE.parent.parent
INPUTS = {
    "row_26/source_force/readings.json": "057bf8aba01105f24e0ecc7b9d6c65164b4bcf9468a74ab3aa71d51e8d8fee33",
    "row_26/material_equivalence/recoil.json": "81c30692105d01c55a80a65359839ba571d1343e8dbe4cfaf770ad5c371c3e91",
}
SHOTS = 2**29
# Each of six preparations gets at most 12 binary panel marginals, including
# both margins of each multinomial phase analyzer. The covers may be dependent.
EPS = math.sqrt(math.log(2 * 6 * 12 / 0.005) / (2 * SHOTS))
OUT = HERE / "readings.json"


def pinned():
    result = []
    for name, expected in INPUTS.items():
        raw = (OW / name).read_bytes()
        if sha256(raw).hexdigest() != expected:
            raise ValueError(f"Wrong input: {name}")
        result.append(json.loads(raw))
    return result


def acquire(archive, ring):
    # The two-endpoint service reader validates the votes and rank on every
    # facing port in the registered material. Only three radial layers are read.
    from ..causal_stationarity.shared_birth_diamond import mounted_rows, MANIFESTS
    from ..guard_reconstruction.sphere_transfer import services

    panels = []
    for radius in (3000, 7904):
        row = mounted_rows(archive, radius)
        at = services(row)
        frontier, seen = set(ring), set(ring)
        for _ in range(2):
            frontier = {v for u in frontier for v in at(u)} - seen
            seen.update(frontier)
        panels.append(
            [[u, [[v, int(at(u).get(v, 0))] for v in row(u)[0]]] for u in sorted(seen)]
        )
    assert panels[0] == panels[1]
    return dict(
        release="20261203-electric-seams-v1", manifests_sha256=MANIFESTS, rows=panels[0]
    )


def edge(a, b):
    return tuple(sorted((a, b)))


def cut_test(ring, rows):
    # Bounded positive control: put compensated opposite unit charges at the
    # ends of an enrolled route crossing all three source-surrounding cuts.
    g = {a: {b: w for b, w in vs if w > 0} for a, vs in rows}
    volume = set(ring)
    cuts = []
    prev = {u: None for u in ring}
    frontier = set(ring)
    for radius in range(3):
        assert all(u in g for u in volume)
        cuts.append(sorted((u, v) for u in volume for v in g[u] if v not in volume))
        new = set()
        for u in sorted(frontier):
            for v in sorted(g[u]):
                if v in volume or v in new:
                    continue
                if v in g:
                    assert g[v][u] == g[u][v]
                new.add(v)
                prev[v] = u
        volume.update(new)
        frontier = new
    tip = min(frontier)
    route = [tip]
    while prev[route[-1]] is not None:
        route.append(prev[route[-1]])
    route.reverse()
    assert len(route) == 4
    # A native charged control swap writes one third-unit across each edge,
    # restoring every intermediate stock; its separated ends carry opposite
    # differences relative to the same initially compensated calibration.
    plus = swap_term(1, 4, 0)
    assert abs(plus.flux) == 1 and (plus.left, plus.right) == (4, 1)
    writes = {
        edge(a, b): int(plus.flux) * (1 if a < b else -1)
        for a, b in zip(route, route[1:])
    }
    fs = [
        sum(writes.get(edge(a, b), 0) * (1 if a < b else -1) for a, b in cut)
        for cut in cuts
    ]
    assert fs == [plus.flux] * 3
    short = [
        sum(
            (
                int(plus.flux)
                if (u, v) == tuple(route[:2])
                else -int(plus.flux)
                if (v, u) == tuple(route[:2])
                else 0
            )
            for u, v in cut
        )
        for cut in cuts
    ]
    assert short == [plus.flux, 0, 0]
    # Every term in each neutral source arm leaves all pointers unchanged.
    assert all(swap_term(a, b, 0).flux == 0 for a in (0, 4) for b in (0, 4))
    return dict(
        enrolled_crossings=[len(x) for x in cuts],
        crossing_seams=cuts,
        charged_control_route=route,
        charged_flux=fs,
        charge_stopped_after_first_crossing=short,
        neutral_flux=[0] * 3,
    )


def native():
    labels = np.eye(6, dtype=int)
    bonds = []
    for j in range(6):
        k = (j + 1) % 6
        h = np.zeros((6, 6), dtype=int)
        for i in range(6):
            # Stock 0 is a vacancy in neutral stock 4. Preserve the native
            # field in every coherent branch of the registered exchange.
            a, b = (0 if i == i0 else 4 for i0 in (j, k))
            term = swap_term(a, b, 0)
            assert term.flux == 0 and (term.left, term.right) == (b, a)
            h[i, i] += 16 * int(a != b) + 1
            h[k if i == j else j if i == k else i, i] -= 1
        bonds.append(h)
    total = sum(bonds)
    translation = np.roll(labels, 1, axis=0)
    grading = np.diag([1, -1] * 3)
    assert np.array_equal(total, 34 * labels - translation - translation.T)
    assert np.array_equal(grading @ total @ grading, 68 * labels - total)
    for i in range(6):
        a, b, c = bonds[(i - 1) % 6], bonds[i], bonds[(i + 1) % 6]
        assert np.array_equal(total @ b - b @ total, (a @ b - b @ a) - (b @ c - c @ b))
    return total / 2, [h / 2 for h in bonds], grading


def interval(v, e):
    return [math.floor((v - e) * 1e6) / 1e6, math.ceil((v + e) * 1e6) / 1e6]


def multiplies(a, b):
    return [op(x * y for x in a for y in b) for op in (min, max)]


def trials(m, H, bonds, clock, rng):
    k = m * math.pi / 3
    state = np.exp(1j * k * np.arange(6)) / math.sqrt(6)
    E = 17 - math.cos(k)
    assert np.linalg.norm(H @ state - E * state) < 2e-14
    # Nearest-neighbour Y measures probability current after division by two.
    # A native full swap of 1 and 2 before analysis turns the 0,2 analyzer
    # into a physical 0,1 comparison, with zero charge write.
    observations = {}

    def coherence(label, a, b, rotation):
        p = [abs(state[a] + sign * rotation * state[b]) ** 2 / 2 for sign in (1, -1)]
        counts = rng.multinomial(SHOTS, p + [1 - sum(p)])
        observations[label] = counts.tolist()
        return (counts[0] - counts[1]) / SHOTS

    x = coherence("source_weight_bond_45", 4, 5, 1)
    y = coherence("source_speed_bond_34", 3, 4, -1j)
    hs = interval(17 - 3 * x, 6 * EPS)
    prob = interval(y / 2, EPS)
    predicted = multiplies(hs, prob)
    ys = [
        coherence(label, a, b, -1j)
        for label, a, b in (
            ("held_01", 0, 1),
            ("held_12", 1, 2),
            ("held_02_after_swap", 0, 2),
        )
    ]
    current = (17 * (ys[0] + ys[1]) - ys[2]) / 4
    measured = interval(current, 2 * EPS * (35 / 4))
    J = 1j * (bonds[0] @ bonds[1] - bonds[1] @ bonds[0])
    q = float((state.conj() @ J @ state).real)
    assert abs(q - E * math.sin(k) / 6) < 1e-14
    assert measured[0] <= q <= measured[1] and predicted[0] <= q <= predicted[1]
    # Actual two-time stock reader: first owner records absence; the second
    # counts a vacancy at its site. Keep the joint probability per launch.
    absent = state.copy()
    absent[0] = 0
    date = (clock[0] + clock[1]) / 2
    edges = [1, 5]
    prior = np.abs((expm(-1j * H * date) @ absent)[edges]) ** 2
    actual = np.abs((expm(-1j * H / 16) @ absent)[edges]) ** 2
    hits = rng.multinomial(SHOTS, [*actual, 1 - sum(actual)])
    assert max(abs(hits[:2] / SHOTS - prior)) < EPS + 2 * (clock[1] - clock[0])
    return dict(
        mode=m,
        energy=round(E, 12),
        energy_from_counts=hs,
        material_probability_current=prob,
        predicted_energy_current=interval(
            sum(predicted) / 2, (predicted[1] - predicted[0]) / 2
        ),
        measured_energy_current=measured,
        exact_current=round(q, 12),
        phase_counts=observations,
        ordered_stock_joint_counts=hits.tolist(),
        stock_forecast_at_hand_midpoint=[round(v, 12) for v in prior],
    )


def run():
    source, acquisition = pinned()
    raw_cut = (HERE / "cuts.json").read_bytes()
    assert (
        sha256(raw_cut).hexdigest()
        == "6d1625f7f9d9e3c0cbd049957efe1ec0d8430632e16b51c15cce28dcee75c3a8"
    )
    material = json.loads(raw_cut)
    assert (
        source["manifests"] == acquisition["manifests"] == material["manifests_sha256"]
    )
    ring = source["exterior_ring"]
    assert ring == source["optical"]["faces"][0] and ring == acquisition["ring"]
    g = {u: dict(links) for u, links in material["rows"]}
    assert all(g[u][v] == g[v][u] > 0 for u, v in zip(ring, ring[1:] + ring[:1]))
    hand = acquisition["arms"][0]["observer_hand"]
    clock = [v * 1e-12 for v in hand["time_interval_picounits"]]
    assert acquisition["hand_pair"] == ring[:2] and clock[0] < 1 / 16 < clock[1]
    assert CHARGE_THIRDS[0] == CHARGE_THIRDS[4] == 0
    H, bonds, D = native()
    # Opposing cuts of a cell consist of disjoint native bonds. Verify the
    # paper's current identity for all three two-owner cells and every union.
    A, B = bonds[::2], bonds[1::2]
    comm = lambda x, y: x @ y - y @ x
    local = [A[j] + (B[j - 1] + B[j]) / 2 for j in range(3)]
    entering_next = [1j * comm(B[j], A[(j + 1) % 3] - A[j]) / 2 for j in range(3)]
    assert all(
        not comm(B[j], B[(j + 1) % 3]).any() and not comm(A[j], A[(j + 1) % 3]).any()
        for j in range(3)
    )
    for mask in range(8):
        region = [j for j in range(3) if mask >> j & 1]
        zero = np.zeros_like(H)
        total_in = sum((entering_next[j - 1] - entering_next[j] for j in region), zero)
        assert np.array_equal(
            1j * comm(H, sum((local[j] for j in region), zero)), total_in
        )
    for k in (0, 1, 2, 3, -1, -2):
        v = np.exp(1j * k * math.pi * np.arange(6) / 3) / math.sqrt(6)
        x = (17 - math.cos(k * math.pi / 3)) * math.sin(k * math.pi / 3) / 6
        assert all(abs(v.conj() @ gate @ v - x) < 1e-14 for gate in entering_next)
    modes = (0, 1, 2, 3, -1, -2)
    rng = np.random.default_rng(26072739)
    reads = [trials(k, H, bonds, clock, rng) for k in modes]
    assert np.allclose(
        [reads[i]["energy"] for i in (0, 1, 2, 3, 5, 4)],
        source["trials"][0]["calibrated_free_energies"],
    )

    # Several adaptive sharp stock questions, on the full event history.
    # The projector chosen at the second and third step depends on its earlier outcomes.
    def tree(m):
        v = np.exp(1j * m * math.pi * np.arange(6) / 3) / math.sqrt(6)
        branches = [(v, 0)]
        for moment, step in enumerate([1 / 16, 3 / 16, 1 / 8]):
            new = []
            for psi, word in branches:
                at = (moment + 2 * word) % 6
                z = expm(-1j * step * H) @ psi
                yes = z * np.eye(6)[at]
                new.extend([(z - yes, 2 * word), (yes, 2 * word + 1)])
            branches = new
        return np.array([np.vdot(psi, psi).real for psi, _ in branches])

    for a, b in ((0, 3), (1, 2), (-1, -2)):
        assert np.max(np.abs(tree(a) - tree(b))) < 1e-14
    assert (
        reads[1]["measured_energy_current"][1] < reads[2]["measured_energy_current"][0]
    )
    cut = cut_test(ring, material["rows"])
    assert cut["enrolled_crossings"] == [5, 8, 11]
    return dict(
        release=material["release"],
        manifests_sha256=source["manifests"],
        inputs_sha256=INPUTS,
        ring=ring,
        clock_owners=acquisition["hand_pair"],
        local_time_interval=clock,
        shots_per_analyzer=SHOTS,
        seed=26072739,
        analyzer_coverage_at_least=0.995,
        stock_tree_leaves=8,
        two_owner_cells=[ring[i : i + 2] for i in (0, 2, 4)],
        all_cell_unions_verified=8,
        cut_sample_sha256=sha256(raw_cut).hexdigest(),
        three_nested_boundaries=cut,
        readings=reads,
    )


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--write", action="store_true")
    arg.add_argument("--archive", type=Path)
    args = arg.parse_args()
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    if args.archive:
        source, _ = pinned()
        data = acquire(args.archive, source["exterior_ring"])
        if data != json.loads((HERE / "cuts.json").read_bytes()):
            raise SystemExit("Mounted ring cut differs")
    body = json.dumps(run(), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    elif OUT.read_text() != body:
        raise SystemExit("New ring readings differ")
    print(
        "Verified six neutral material modes, independent energy current and three normalized enclosing flux controls."
    )
