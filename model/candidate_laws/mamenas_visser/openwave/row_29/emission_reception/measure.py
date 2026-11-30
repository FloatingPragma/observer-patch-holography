"""Join a native level-202 emitter, retained gateway and cold collector."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import X, operators

from ...row_09.native_energy_transfer.__main__ import references
from ...row_09.physical_decay.source import local

HERE = Path(__file__).resolve().parent
TAPE = HERE.parents[1] / "row_11" / "long_slice" / "wide_trajectory.npz"
SEEDS = (2026141201, 2026141217)
SHOTS = 2**21
CLOCK_SHOTS = 2**22
PORTS = (0, 1, 2, 3)
TOL = 2e-12
ARMS = (
    "joint",
    "uncompensated",
    "emission_axis_copied",
    "separate_gateway",
    "parked_collector",
    "cold",
)
READS = (
    "first_gate_endpoint",
    "second_gate_endpoint",
    "collector_left",
    "collector_right",
    "other",
)


def select(cfg):
    geometry = sim.certified_gateways(cfg, 202)
    draw = sim.wide_draws(202)
    with np.load(TAPE, allow_pickle=False) as data:
        owners = tuple(map(int, data["owners"]))
        words, banks, clicks = data["words"], data["sign_banks"], data["click_words"]
        meta = json.loads(str(data["metadata"]))
    assert (meta["level"], meta["sweeps"], meta["arm"], len(owners)) == (
        202,
        48,
        "native",
        409,
    )
    index = {owner: i for i, owner in enumerate(owners)}

    @cache
    def stock(owner, port):
        i = index[owner]
        assert not (int(words[i]) >> port) & 1
        ray = X.astype(complex)
        for sweep, row in enumerate(banks[:, i]):
            edges = range(30) if sweep % 2 == 0 else reversed(range(30))
            for seam in edges:
                a, b = law.LABELLING[seam]
                if port in (a, b):
                    ray = sim.rotation(a, b, int(row[seam]).bit_count()) @ ray
            if port in geometry(owner):
                slot = geometry(owner).index(port)
                other, back = peer(cfg, 202, owner, slot)
                q = geometry(other)[back]
                assert peer(cfg, 202, other, back) == (owner, slot)
                labels = (port, q) if owner < other else (q, port)
                ray = sim.rotation(*labels, int(row[30 + slot]).bit_count()) @ ray
        click = np.clip(1 - abs(ray[0]) ** 2 - abs(ray[3]) ** 2, 0, 1)
        variates = draw(47, sim.READER, 0, (owner,), 24).reshape(2, 12)[:, port]
        np.testing.assert_array_equal(variates < click, (clicks[-1, i] >> port) & 1)
        np.testing.assert_allclose(np.vdot(ray, ray), 1, atol=TOL, rtol=0)
        return ray

    routes = []
    for owner in owners:
        if int(words[index[owner]]) & 3 or 1 not in geometry(owner):
            continue
        slot = geometry(owner).index(1)
        other, back = peer(cfg, 202, owner, slot)
        if (
            other not in index
            or geometry(other)[back] != 2
            or int(words[index[other]]) & 12
        ):
            continue
        assert peer(cfg, 202, other, back) == (owner, slot)
        np.testing.assert_array_equal(
            banks[:, index[owner], 30 + slot], banks[:, index[other], 30 + back]
        )
        route = ((owner, 0), (owner, 1), (other, 2), (other, 3))
        routes.append((route, [stock(a, b) for a, b in route]))
    assert len(routes) == 10
    return routes


def pair_turns():
    for frame in law.port_vectors():
        np.testing.assert_array_equal(frame[2], -frame[1])
        np.testing.assert_array_equal(frame[3], -frame[0])
    operators0 = []
    for p, q in zip(PORTS[:-1], PORTS[1:], strict=True):
        operators0.append([sum(operators(p, q, bit)) for bit in (0, 1)])
    np.testing.assert_allclose(
        operators0[1], np.broadcast_to(np.eye(6), (2, 6, 6)), atol=TOL, rtol=0
    )
    np.testing.assert_allclose(
        operators0[2][1], operators0[0][1].conj().T, atol=TOL, rtol=0
    )
    return operators0


def act(tensor, matrix, pos):
    return np.moveaxis(np.tensordot(matrix, tensor, axes=(1, pos)), 0, pos)


def branch(tensor, pos, bit, unitary):
    compared = (tensor + (1 - 2 * bit) * np.swapaxes(tensor, pos, pos + 1)) / 2
    return act(act(compared, unitary, pos), unitary, pos + 1)


def norm(tensor):
    return float(np.vdot(tensor, tensor).real)


def arrival(tensor, at, observer, ground):
    select = [ground.conj()] * 4
    probability = 0.0
    for ray in observer if isinstance(observer, tuple) else (observer,):
        select[at] = ray.conj()
        probability += abs(np.einsum("abcd,a,b,c,d->", tensor, *select)) ** 2
    return probability


def native_law(launch, detector, modes, turns, arm):
    ground, upper_a, upper_b = modes.T
    pg = np.outer(ground, ground.conj())
    energy = [np.outer(v, v.conj()) for v in (upper_a, upper_b)]
    raised = sum(energy)
    initial = np.einsum("a,b,c,d->abcd", launch, ground, ground, ground)
    result = np.zeros((2, 2, 2, len(READS)))
    emission_refusal = np.zeros(2)
    for es in range(2):
        emitted = branch(initial, 0, es, turns[0][es])
        selected = act(act(emitted, pg, 0), raised, 1)
        emission_refusal[es] = max(0, norm(emitted) - norm(selected))
        states = (
            [act(selected, projector, 1) for projector in energy]
            if arm == "emission_axis_copied"
            else [selected]
        )
        for source in states:
            for gs in range(2):
                linked = branch(source, 1, gs, turns[1][gs])
                if arm == "separate_gateway" and norm(source):
                    linked = np.sqrt(norm(linked) / norm(source)) * source
                for rs in range(2):
                    if arm == "parked_collector" and rs:
                        continue
                    terminal = (
                        linked
                        if arm == "parked_collector"
                        else branch(linked, 2, rs, turns[2][rs])
                    )
                    analysis = detector
                    if arm != "uncompensated":
                        analysis = tuple(
                            turns[2][rs] @ turns[0][es] @ v for v in detector
                        )
                    weights = [
                        arrival(terminal, 1, (upper_a, upper_b), ground),
                        arrival(terminal, 2, (upper_a, upper_b), ground),
                        *(arrival(terminal, 3, v, ground) for v in analysis),
                    ]
                    remainder = norm(terminal) - sum(weights)
                    assert abs(remainder) < TOL
                    result[es, gs, rs] += np.r_[weights, max(0, remainder)]
    np.testing.assert_allclose(
        result.sum() + emission_refusal.sum(), 1, atol=TOL, rtol=0
    )
    return emission_refusal, result


def clock(rng, modes, turns):
    ground = modes[:, 0]
    readings = []
    margin = np.sqrt(np.log(2 * 4096 / 0.01) / (2 * CLOCK_SHOTS))
    for i, turn in enumerate((turns[0][1], turns[2][1])):
        bank = []
        for mode in modes[:, 1:].T:
            delivered = turn @ ((ground + mode) / np.sqrt(2))
            counts = []
            for phase in (1, 1j):
                reference = (ground + phase * mode) / np.sqrt(2)
                p = abs(np.vdot(reference, delivered)) ** 2
                counts.append(int(rng.binomial(CLOCK_SHOTS, p)))
            observation = np.array(counts) * (2 / CLOCK_SHOTS) - 1
            angle = float(
                np.arctan2(observation[1], observation[0]) * (-1 if i == 0 else 1)
            )
            radius = float(
                np.arcsin(2 * np.sqrt(2) * margin / np.linalg.norm(observation))
            )
            bank.append(
                {
                    "X_Y_plus": counts,
                    "clock_polarity": -1 if i == 0 else 1,
                    "gap": angle,
                    "interval": [angle - radius, angle + radius],
                }
            )
        readings.append(bank)
    return readings


def sample(rng, prep, refusal, probabilities):
    enrollment = []
    for pattern in product((0, 1), repeat=4):
        enrollment.append(float(np.prod(np.where(pattern, prep, 1 - prep))))
    offered = rng.multinomial(SHOTS, np.array(enrollment) / sum(enrollment))
    p = np.r_[refusal, probabilities.ravel()]
    telemetry = rng.multinomial(int(offered[-1]), p / p.sum())
    return {
        "preparation_by_four_bit_pattern": offered.tolist(),
        "emission_refused_by_sign": telemetry[:2].tolist(),
        "ordered_signs_and_outcomes": telemetry[2:]
        .reshape(probabilities.shape)
        .tolist(),
    }


def run(protocol):
    routes = select(sim.read_protocol(protocol))
    modes, expected_gaps = references()[0][0]
    ground, upper_a, upper_b = modes.T
    turns = pair_turns()
    np.testing.assert_allclose(
        local(0, 1, 0)[0][:, 0, 1], [0.25, 0.25], atol=TOL, rtol=0
    )
    preparations = {
        "Z": (upper_a, upper_b),
        "X": ((upper_a + upper_b) / np.sqrt(2), (upper_a - upper_b) / np.sqrt(2)),
        "Y": (
            (upper_a + 1j * upper_b) / np.sqrt(2),
            (upper_a - 1j * upper_b) / np.sqrt(2),
        ),
    }
    tests = {}
    for arm in ARMS:
        for axis, basis in preparations.items():
            for sign, source in enumerate(basis):
                launch = ground if arm == "cold" else source
                refusal, probabilities = native_law(launch, basis, modes, turns, arm)
                success = probabilities[..., 2:4].sum()
                expected = (
                    0
                    if arm in {"cold", "parked_collector", "separate_gateway"}
                    else 1 / 8
                )
                assert abs(success - expected) < TOL
                if arm == "joint":
                    np.testing.assert_allclose(
                        probabilities[..., 2 + sign], 1 / 64, atol=TOL, rtol=0
                    )
                    assert probabilities[..., 3 - sign].sum() < TOL
                if arm == "emission_axis_copied" and axis in {"X", "Y"}:
                    np.testing.assert_allclose(
                        probabilities[..., 2], probabilities[..., 3], atol=TOL, rtol=0
                    )
                tests[(arm, axis, sign)] = (launch, refusal, probabilities)

    labs = [np.random.default_rng(seed) for seed in SEEDS]
    clocks = [clock(rng, modes, turns) for rng in labs]
    for station in clocks:
        for side in station:
            for read, target in zip(side, expected_gaps[1:], strict=True):
                assert read["interval"][0] < target < read["interval"][1]
    rows = []
    counts = {arm: {axis: [0, 0] for axis in preparations} for arm in ARMS}
    for route, stocks in routes:
        packets = []
        for (arm, axis, sign), (launch, refusal, probabilities) in tests.items():
            prep = (
                abs(
                    np.einsum(
                        "ij,ij->i",
                        np.array([launch, ground, ground, ground]).conj(),
                        stocks,
                    )
                )
                ** 2
            )
            banks = [sample(lab, prep, refusal, probabilities) for lab in labs]
            for bank in banks:
                readings = np.sum(bank["ordered_signs_and_outcomes"], axis=(0, 1, 2))
                counts[arm][axis][0] += int(readings[2 + sign])
                counts[arm][axis][1] += int(readings[3 - sign])
            packets.append(
                {"arm": arm, "axis": axis, "launch": sign, "stations": banks}
            )
        rows.append(
            {"route": [[str(owner), port] for owner, port in route], "banks": packets}
        )
    assert all(
        matching > 0 and other == 0 for matching, other in counts["joint"].values()
    )
    assert all(
        not any(pair)
        for arm in ("cold", "parked_collector", "separate_gateway")
        for pair in counts[arm].values()
    )
    return {
        "formation_sha256": sha256(TAPE.read_bytes()).hexdigest(),
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "addresses": len(routes),
        "seeds": SEEDS,
        "shots_per_bank": SHOTS,
        "clock_shots_per_quadrature": CLOCK_SHOTS,
        "clock_records": clocks,
        "terminal_labels": READS,
        "collected_matching_and_other": counts,
        "raw_records": rows,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    target = HERE / "records.json.gz"
    data = (json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n").encode()
    if args.write:
        with target.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    elif gzip.decompress(target.read_bytes()) != data:
        raise ValueError("Joined emission and receiver records differ")
    print(json.dumps(result["collected_matching_and_other"], indent=2))


if __name__ == "__main__":
    main()
