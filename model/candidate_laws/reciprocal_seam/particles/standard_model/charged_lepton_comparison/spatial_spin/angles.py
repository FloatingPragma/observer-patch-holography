"""Test calibrated turns in each of three stationary lines, against the actual port maps."""

import argparse
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from ..weak_reactions.cascade import CAMERA, RUNS
from .columns import CERT, exchange_map, lower_comparison
from .rigidity import symmetry_bound
from .seven import HERE, WORDS
from .sky import UNIT, X, Y, Z

I35 = sp.eye(35)
R3 = sp.sqrt(3)
TRINE = [Z, (-Z + R3 * X) / 2, (-Z - R3 * X) / 2]
FOURTH = (-Z + (sp.sqrt(5) * X + 2 * Y) / R3) / 2
BRANCH = [(1, 2), (1, 3), (2, 3)]
PAIRS = list(combinations(range(7), 2))


def reader(collider):
    # Reconstruct the 35 labels directly and independently check the electric
    # readings on all twelve core links from the six pairs of branch offsets.
    data = json.loads(
        (HERE.parent / "independent_energy" / "seven_relay.json").read_bytes()
    )
    info, raw = data["layout"], data["collider"]
    assert info["manifests"] == RUNS and info["release"] == "20261203-electric-seams-v1"
    camera = (collider / CAMERA).read_bytes()
    assert sha256(camera).hexdigest() == info["camera_sha256"]
    record = next(
        row for row in json.loads(camera)["nodes"] if row[0] == info["sites"][1]
    )
    ports = [record[3][record[4].index(x)] for x in info["relays"][:3]]
    assert record[0] == 1569391557 and ports == [8, 2, 0]
    for pos, (i, j) in enumerate(PAIRS):
        path = info["transpositions"][pos]
        assert [path[0], path[-1]] == [info["sites"][k] for k in (i, j)]
    assert [[i for i, c in enumerate(w) if c == 4] for w in WORDS] == info[
        "upper_triples"
    ]
    assert raw["compared_transposition_words"] == 735
    for w, price in zip(WORDS, raw["active_costs"], strict=True):
        assert price == sum(
            (3 * sum(w[i] == 5 for i in distal) - offset) ** 2
            for distal, offset in zip(info["distal"], info["offsets"], strict=True)
        )
    subset = {
        k: raw[k]
        for k in [
            "active_costs",
            "common_exterior_squares",
            "compared_transposition_words",
            "source_amplitudes_times_sqrt_eight",
            "reader_sha256",
            "wasm_sha256",
        ]
    }
    for k in [
        "camera_sha256",
        "sites",
        "relays",
        "transpositions",
        "upper_triples",
        "offsets",
        "distal",
    ]:
        subset[k] = info[k]
    return ports, raw, sha256(json.dumps(subset, sort_keys=True).encode()).hexdigest()


def calibrated_geometry(ports):
    # The three axes are *differences* between the physical port vectors.
    # The vertices of the triangle and these reflection axes are distinct.
    frames = oriented_cell_frames()[0]
    charts = json.loads(CERT.read_bytes())["port_maps_and_native_word_witnesses"]
    registered = {tuple(row["map"]) for row in charts}
    assert len(registered) == 60
    a, b, c = [frames[:, j] for j in ports]
    scale = a.dot(a)
    assert all(
        sp.simplify(u.dot(v) / scale) == -sp.sqrt(5) / 5
        for u, v in combinations([a, b, c], 2)
    )
    D = sp.Matrix.hstack(a - b, c - a, b - c)
    d2 = sp.simplify(D[:, 0].dot(D[:, 0]))
    assert (D.T * D / d2).applyfunc(sp.simplify) == (3 * sp.eye(3) - sp.ones(3)) / 2
    # The additional axis through port 5 is obtained by rotating the
    # second around the first. Take its angle from the independent chart.
    fourth = frames[:, 5] - a
    n0, n1 = [D[:, i] for i in range(2)]
    assert sp.simplify(fourth.dot(fourth) - d2) == 0
    assert sp.simplify(fourth.dot(n0) / d2) == -sp.Rational(1, 2)
    assert sp.simplify((4 * fourth.dot(n1) / d2 - 1) / 3) == sp.sqrt(5) / 3
    assert (
        sp.simplify(
            4 * n0.dot(n1.cross(fourth)) / (3 * d2 ** sp.Rational(3, 2))
            - sp.Rational(2, 3)
        )
        == 0
    )
    D = D.row_join(fourth)
    perms = []
    for j in range(4):
        flip = 2 * D[:, j] * D[:, j].T / d2 - sp.eye(3)
        assert sp.simplify(flip.det()) == 1
        targets = (flip * frames).applyfunc(sp.simplify)
        cols = [frames[:, k] for k in range(12)]
        perm = tuple(cols.index(targets[:, k]) for k in range(12))
        assert perm in registered
        perms.append(perm)
    # A registered proper half turn reverses the trivalent triangle while
    # exchanging the selected two tips. Check this on all three contacts.
    for perm, (i, j) in zip(perms[:3], BRANCH, strict=True):
        for k in [1, 2, 3]:
            other = j if k == i else i if k == j else k
            assert frames[:, perm[ports[k - 1]]] == -frames[:, ports[other - 1]]

    def compose(p, q):
        return tuple(p[j] for j in q)

    group = {tuple(range(12))}
    while True:
        more = group.union(compose(p, q) for p in perms[:3] for q in group)
        if group == more:
            break
        group = more
    assert len(group) == 6 and group <= registered
    # A right-handed extension is calibration. Independently check *all*
    # effects including those outside the trivalent aperture numerically.
    d = np.asarray(D, dtype=float) / np.sqrt(float(d2))
    z = d[:, 0]
    x = (d[:, 1] - d[:, 2]) / np.sqrt(3)
    frame = np.stack([x, np.cross(z, x), z])
    np.testing.assert_allclose(frame @ frame.T, np.eye(3), atol=2e-15)
    f = np.asarray(frames, dtype=float) / np.sqrt(float(scale))
    identity = np.eye(2)
    pauli = np.array([X, Y, Z], dtype=complex)

    def sigma(n):
        return np.einsum("i,ijk->jk", n, pauli)

    effects = [(identity + sigma(ray)) / 2 for ray in (frame @ f).T]

    def close(a, b):
        np.testing.assert_allclose(a, b, rtol=0, atol=2e-14)

    for i, j in np.ndindex(12, 12):
        close(np.trace(effects[i] @ effects[j]), (1 + f[:, i] @ f[:, j]) / 2)
    rotations = {}
    for j, (s, perm) in enumerate(zip(TRINE + [FOURTH], perms, strict=True)):
        t = np.array(s, dtype=complex)
        close(sigma(frame @ d[:, j]), t)
        rotations[perm] = 1j * t
        for i in range(12):
            close(t @ effects[i] @ t, effects[perm[i]])
    # Enumerate the image in the *exact* port group. Then use one matrix
    # for each port permutation to cross-check both signs numerically.
    lifts = {tuple(range(12)): identity}
    while True:
        before = len(lifts)
        for p, u in rotations.items():
            for q, v in list(lifts.items()):
                r = compose(p, q)
                if r not in lifts:
                    lifts[r] = u @ v
                else:
                    signed = lifts[r]
                    close(
                        u @ v,
                        signed
                        if (u @ v @ signed.conj().T).trace().real > 0
                        else -signed,
                    )
        if len(lifts) == before:
            break
    assert set(lifts) == registered
    for perm, t in lifts.items():
        close(np.linalg.det(t), 1)
        for i in range(12):
            close(t @ effects[i] @ t.conj().T, effects[perm[i]])
    # A half turn squared is -I, so both lifts of every chart are available.
    # The nontrivial commuting half turns have opposite pulse-order signs.
    order_two = {
        p: u
        for p, u in lifts.items()
        if p != tuple(range(12)) and compose(p, p) == tuple(range(12))
    }
    orthogonal = 0
    for (p, u), (q, v) in combinations(order_two.items(), 2):
        if compose(p, q) == compose(q, p):
            close(u @ v, -v @ u)
            orthogonal += 1
    assert len(order_two) == orthogonal == 15
    return dict(
        observer=1569391557,
        ports_toward_0_2_3=ports,
        port_dot="-1/sqrt(5)",
        same_result_for_true_port_rays="(1-1/sqrt(5))/2",
        measured_trine_same_result="1/4",
        maximum_error_lower_bound_real_axes="(1-2/sqrt(5))/4",
        difference_axes_order=["8 minus 2", "0 minus 8", "2 minus 0"],
        difference_axis_dot="-1/2",
        port_certificate_sha256=sha256(CERT.read_bytes()).hexdigest(),
        proper_half_turn_maps=perms[:3],
        distinct_generated_maps=len(group),
        total_registered=len(registered),
        extra_axis="5 minus 8",
        extra_half_turn=perms[3],
        delay_cos_sin=["sqrt(5)/3", "2/3"],
        extended_proper_maps=len(lifts),
        signed_lifts=2 * len(lifts),
        calibrated_tests={
            "half_angle": 144,
            "covariance": 720,
            "perpendicular_pairs_of_half_turns": orthogonal,
            "numerical_tolerance": 2e-14,
        },
    )


def prepare(raw):
    swaps = {e: sp.Matrix(exchange_map(WORDS, *e)) for e in PAIRS}
    odds = {e: (I35 - s) / 2 for e, s in swaps.items()}
    lowering = sp.Matrix(lower_comparison(WORDS))
    prices = sp.diag(*raw["active_costs"])
    exterior = raw["common_exterior_squares"]
    active = [
        e
        for e in PAIRS
        if len(set(e) & {1, 2, 3}) == 1 or e in [(0, 5), (0, 6), (4, 5), (4, 6)]
    ]
    energy = sum((odds[e] for e in active), (prices + exterior * I35) / 36)
    assert len(active) == 16 and exterior == 118
    assert all(swaps[e] * energy == energy * swaps[e] for e in BRANCH)
    v = sp.Matrix(raw["source_amplitudes_times_sqrt_eight"])
    assert lowering * v == sp.zeros(21, 1) and v.dot(v) == 8
    columns = []
    pairs = []
    records = []
    for i, (f, g) in enumerate([(0, 0), (0, 1), (1, 1)]):
        tag = (odds[0, 4] if f else I35 - odds[0, 4]) * (
            odds[5, 6] if g else I35 - odds[5, 6]
        )
        incoming = swaps[0, 3] * v if i == 1 else v
        a = tag * incoming
        # Prepare both directions by actual flags rather than an eigenbasis.
        b = (I35 - odds[1, 2]) * odds[1, 3] * a
        assert (
            a.dot(a) / 8
            == [sp.Rational(3, 4), sp.Rational(3, 16), sp.Rational(1, 4)][i]
        )
        assert b.dot(b) / a.dot(a) == sp.Rational(3, 16) and a.dot(b) == 0
        block = sp.Matrix.hstack(-b / sp.sqrt(b.dot(b)), a / sp.sqrt(a.dot(a)))
        for v0 in [-b, a]:
            columns.append(v0 * sp.ilcm(*[x.q for x in v0]))
        assert block.T * block == UNIT
        test = lowering.col_join(prices - 30 * I35).col_join(I35 - tag)
        assert test * block == sp.zeros(test.rows, 2) and test.rank() == 33
        price = sp.Rational(148, 36) + 6 - i
        assert energy * block == block * price
        for e, t in zip(BRANCH, TRINE, strict=True):
            assert (swaps[e] * block - block * t).applyfunc(sp.simplify) == sp.zeros(
                35, 2
            )
        # Third incident endpoint, across the logical parent link, is a
        # deliberately different physical comparison from the 23 transposition.
        leakage = (I35 - block * block.T) * swaps[0, 1] * block
        eigen = sorted((leakage.T * leakage).eigenvals(multiple=True))
        assert min(eigen) > 0
        # The two lower-count readouts of the first branch distinguish directions.
        # Their signal reverses on the middle energy tag.
        for j, t in zip([3, 2, 1], TRINE, strict=True):
            count = sp.diag(*(int(w[j] == 5) for w in WORDS))
            mean = block.T * count * block
            expected = 4 * UNIT / 9 + t / 9 if i == 1 else 2 * UNIT / 3 - t / 3
            assert mean == expected
        records.append(
            dict(
                flags=[f, g],
                absolute_action=str(price),
                launch_after_optional_03=str(a.dot(a) / 8),
                second_given_launch="3/16",
                incident_01_loss_bounds=list(map(str, eigen)),
                lower_on_3_2_1_in_order="4 I/9 + S/9" if i == 1 else "2 I/3 - S/3",
            )
        )
        pairs.append(block)
    integer = np.asarray(sp.Matrix.hstack(*columns), dtype=np.int64)
    return odds, energy, pairs, records, symmetry_bound(WORDS, integer)


def pulses(odds, energy, pairs):
    # Exact identities in every invariant pair.
    a, b, c = TRINE
    assert a + b + c == sp.zeros(2)
    assert (a * b - b * a) / (sp.I * R3) == Y
    assert (a * b) ** 3 == UNIT and ((sp.I * a) * (sp.I * b)) ** 3 == -UNIT
    p, q, r = [(UNIT - t) / 2 for t in TRINE]
    assert p + q == UNIT + c / 2 and q + r == UNIT + a / 2 and p + r == UNIT + b / 2
    assert p + 2 * r == 3 * UNIT / 2 + R3 * X / 2
    assert X * Z == -Z * X
    assert FOURTH**2 == UNIT
    assert (b * FOURTH + FOURTH * b).applyfunc(sp.simplify) == (
        1 + sp.sqrt(5)
    ) * UNIT / 2
    assert ((b * FOURTH) ** 5).applyfunc(sp.simplify) == -UNIT
    # Neither the preparation nor the reading uses a synthesized port
    # projector. Compare the actual odd flags on 13 before and after turns.
    flip = []
    for j in [1, 2]:
        turn = (b * FOURTH) ** j
        count = sp.simplify(sp.trace((UNIT - q) * turn * q * turn.H))
        assert count == (5 + (-1) ** j * sp.sqrt(5)) / 8
        flip.append(str(count))
    assert all(
        sp.trace(u * v) == sp.Rational(1, 4) for u, v in combinations((p, q, r), 2)
    )
    # Confirm complete 35-word propagations without any terminal selection.
    # The matched reference keeps the active work, including the exterior.
    full = np.array(energy, dtype=float)
    base = np.column_stack([np.asarray(pair, dtype=float) for pair in pairs])
    gates = [np.array(odds[e], dtype=float) for e in BRANCH]

    def pulse(gain, time):
        u = expm(-1j * time * (full + gain))
        return expm(1j * time * full) @ u

    residuals = []

    def check(actual, want):
        residuals.append(np.linalg.norm(actual - want))

    for j, axis in enumerate(TRINE):
        single = gates[j]
        pair = sum(gates) - single
        target = base @ np.kron(np.eye(3), np.array(axis, dtype=complex))
        check(pulse(single, np.pi) @ base, target)
        check(pulse(pair, np.pi) @ base, 1j * target)
        check(pulse(pair, 2 * np.pi) @ base, -base)
        check(pulse(pair, 4 * np.pi) @ base, base)
        # Same axis, *same sense*, same angular speed, opposite central sign.
        check(pulse(pair + sum(gates), 2 * np.pi) @ base, base)
    half_z = pulse(gates[0], np.pi)
    half_x = pulse(gates[0] + 2 * gates[2], np.pi / np.sqrt(3))
    check((half_z @ half_x + half_x @ half_z) @ base, np.zeros_like(base))
    # A trine replacement gives 1/4 in the same balanced order detector.
    trial = pulse(gates[1], np.pi)
    check((half_z @ trial + trial @ half_z) @ base, -base)
    theta = np.arctan2(2, np.sqrt(5))
    branch = pulse(gates[0] + gates[2], np.pi)
    tilted = pulse(gates[0], 2 * np.pi - theta) @ branch @ pulse(gates[0], theta)
    check(
        tilted @ base, 1j * base @ np.kron(np.eye(3), np.array(FOURTH, dtype=complex))
    )
    # Three repeats implement the inverse iB on the retained pair.
    fifth = np.linalg.matrix_power(branch, 3) @ tilted
    for j, probability in enumerate([(5 - np.sqrt(5)) / 8, (5 + np.sqrt(5)) / 8], 1):
        switched = (
            (np.eye(35) - gates[1]) @ np.linalg.matrix_power(fifth, j) @ gates[1] @ base
        )
        check(switched.conj().T @ switched, probability * (base.T @ gates[1] @ base))
    check(np.linalg.matrix_power(fifth, 5) @ base, -base)
    check(np.linalg.matrix_power(fifth, 10) @ base, base)
    assert max(residuals) < 2e-12
    return dict(
        restrictions=["Z", "(-Z+sqrt(3) X)/2", "(-Z-sqrt(3) X)/2"],
        single_pi="S",
        other_two_pi="i S",
        other_two_at_2pi_4pi=[-1, 1],
        add_all_three_at_2pi_4pi=[1, 1],
        three_two_turn_products=-1,
        single_swap_cycle_cubed=1,
        fifth_turn_after_5_and_10=[-1, 1],
        measured_13_flip_after_1_and_2=flip,
        opposite_order_bright="0",
        trine_order_control="1/4",
        complete_propagations_checked=len(residuals),
        norm_tolerance=2e-12,
    )


def experiment(collider):
    ports, raw, digest = reader(collider)
    geometry = calibrated_geometry(ports)
    odds, energy, pairs, records, bound = prepare(raw)
    return dict(
        release="20261203-electric-seams-v1",
        manifests=RUNS,
        relay_input_subset_sha256=digest,
        geometry=geometry,
        channels=records,
        order_five_test=bound,
        pulses=pulses(odds, energy, pairs),
        scope="Same c4 relay and connected work on both arms. Supplied coherent pulses and spatial assignment. The spin axes are differences of ports. No physical reorientation or identification of a lepton is assumed.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    raw = json.dumps(experiment(args.collider), indent=2) + "\n"
    if args.verify:
        assert raw == (HERE / "angles.json").read_text()
        print(
            "Verified the relay lines, trine, difference axes, phase and order comparisons."
        )
    else:
        print(raw, end="")
