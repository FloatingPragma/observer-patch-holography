"""Two phase gaps in the same returning vacancy, read through a calibrated cancellation."""

from itertools import combinations
import json
from math import prod, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event
from ..receipts import same
from . import central, current, moving_dial, return_calibration

RECEIPT = Path(__file__).with_suffix(".json")
LEVELS = [0, 1, 3]
PAIRS = list(combinations(range(3), 2))
# (optional hold port, terminal choice, phase tags for reconstruction).
# Other tags are reserved for prediction.
READERS = [(0, 0, (0, 1)), (1, 0, (3, 4)), (5, 0, (0, 2)), (5, 1, (0, 1, 3))]
KEEP = [5 * i + j for i, (_, _, tags) in enumerate(READERS) for j in tags]
HELD = sorted(set(range(20)) - set(KEEP))


def calibration_read(graph, initial, port, choice):
    """Measure the fixed suffix on a sharp or a two-level reference input."""
    sim = central.opening(graph)
    sim.hands[0] = initial
    weight = 1.0
    for i, j, bit, key, expected in (
        (0, 1, 0, (0, 1), "waiting"),
        (0, current.PEER[port], 0, (0, 0), "odd"),
        (0, 1, 0, (0, 0), "odd"),
        (1, 2, 1, (0, 0), "odd"),
        (0, 1, choice, (0, 0, 1, 1), "strict"),
    ):
        row, answers = sim.compare(event(sim, (i, j), bit), Branch(key))
        assert row["outcome"] == expected
        weight *= prod(
            a["probabilities"][k] for a, k in zip(answers[:2], key[:2], strict=True)
        )
    assert answers[3]["home"] == answers[-1]["home"] == 1
    return (
        weight * answers[3]["probabilities"][1] * np.array(answers[-1]["probabilities"])
    )


def calibration(graph):
    # Columns correspond to populations, then 2 Re(rho_ji), 2 Im(rho_ji)
    # for each pair i < j. No phase advance or port angle enters this inversion.
    def answers(ray):
        return np.concatenate(
            [calibration_read(graph, ray, port, bit) for port, bit, _ in READERS]
        )

    basis = np.eye(5)[LEVELS]
    columns = [answers(ray) for ray in basis]
    for i, j in PAIRS:
        mean = (columns[i] + columns[j]) / 2
        for phase in (1, 1j):
            columns.append(answers((basis[i] + phase * basis[j]) / sqrt(2)) - mean)
    return np.stack(columns, axis=1)


def infnorm(rows):
    # Compare upper endpoints explicitly, even if the intervals overlap.
    return max(sum(abs(x) for x in row).b for row in rows)


def bound(matrix):
    """Check the calibration and certify an inverse-norm bound in exact-model intervals."""
    iv = MPIntervalContext()
    iv.dps = 45
    turns, _, ready, analyser = current.frame()
    gamma = (3 + iv.sqrt(5)) / 2
    q = iv.exp((gamma - 3.5) / 16)
    p = iv.exp((gamma - 3) / 16)
    h = iv.exp((gamma - 4) / 16)
    peer = q**4 * p * (1 - q)
    rows = []
    # After the sign's ready-only marker, two holds, then strict with a D partner.
    for port, bit, _ in READERS:
        suffix = turns[port, -1] @ ready @ ready
        suffix = turns[1, -1] @ ready @ suffix
        strict = turns[1, 2 * bit - 1] @ np.diag([1, 1, 1, -1, -1]) @ ready
        for tag, row in enumerate((analyser @ strict @ suffix)[:, LEVELS]):
            coeff = [z.real**2 + z.imag**2 for z in row]
            for i, j in PAIRS:
                x, y = row[i], row[j]
                coeff += [
                    x.real * y.real + x.imag * y.imag,
                    x.imag * y.real - x.real * y.imag,
                ]
            weight = peer * (11 if tag in (1, 2) else 2) / 15
            rows.append([weight * x for x in coeff])
    exact = np.array(rows, dtype=object)
    np.testing.assert_allclose(
        np.vectorize(current.midpoint)(exact), matrix, atol=1e-13, rtol=0
    )
    inv = np.vectorize(iv.mpf, otypes=[object])(np.linalg.inv(matrix[KEEP]))
    residual = infnorm(np.eye(9) - inv @ exact[KEEP])
    assert residual < 1
    gain = infnorm(inv) / (1 - residual)
    assert gain < 200000
    # Minimum nonzero 2|rho_{j0}| across the seven readings. Each ready
    # amplitude has modulus below one. The stationary peer is least likely.
    b = iv.sqrt((1 - 1 / iv.sqrt(5)) / 2)
    a = iv.sqrt((1 + 1 / iv.sqrt(5)) / 2)
    assert a * b * ((q * h) ** 2 * iv.exp(-22 / 32)) ** 4 > iv.mpf("0.008")
    eps = iv.mpf("1e-13")
    delta = 19 * eps * 200000 / (1 - 18 * eps * 200000)
    # For angular error .0002 in each complex argument use the tangent disk.
    assert iv.sqrt(2) * delta < iv.mpf("0.008") * iv.sin(iv.mpf("0.0002"))
    return dict(
        inverse_bound=200000,
        coherence_floor=0.008,
        absolute_input_error=1e-13,
        angle_error_per_argument=0.0002,
    )


def alias_test():
    iv = MPIntervalContext()
    iv.dps = 45
    gamma = (3 + iv.sqrt(5)) / 2
    # Exact low-period aliases. In a bounded window the upper fringe
    # separates them even allowing an error of .001 on each angle.
    for k in range(1, 65):
        nearest = round(k * d.GAMMA)
        distance = abs(gamma * k - nearest)
        assert distance < 0.5 and distance * 2 * iv.pi > iv.mpf("0.05")
    assert (1 + gamma) * iv.mpf("0.001") < iv.mpf("0.05")
    # For true complex means over a common clock distribution, the sum of
    # cosine deficits bounds the probability of any large in-window error.
    radius = iv.mpf("0.0125")
    assert (1 + gamma) * radius < iv.mpf("0.05")
    assert iv.mpf("0.000002") / (1 - iv.cos(radius)) < iv.mpf("0.026")
    far = 46368
    error = 2 * iv.pi * abs(far * gamma - round(far * d.GAMMA))
    assert 0 < error < iv.mpf("0.000061")
    return dict(
        max_offset=6400,
        angular_tolerance=0.001,
        offset_tolerance=0.016,
        one_low_period_high_cos=float(iv.cos(2 * iv.pi * gamma).mid),
        combined_deficit=0.000002,
        tail_from=0.2,
        tail_upper=0.026,
        remote_periods=far,
        remote_high_error=float(error.mid),
    )


def read(graph, matrix, moving, blocks):
    raw = []
    settings = []
    for port, bit, _ in READERS:
        chance, arm = central.record(graph, (), (port,), bit, moving, None, blocks)
        raw.extend(arm)
        settings.append(chance)
    raw = np.array(raw)
    # Raw rates here have only the proposal factors removed. In particular
    # never normalize each detector row by its own successful work selection.
    z = np.linalg.solve(matrix[KEEP], raw[KEEP])
    prediction = matrix[HELD] @ z
    np.testing.assert_allclose(prediction, raw[HELD], atol=1e-13, rtol=0)
    contrast = z[3::2] + 1j * z[4::2]
    vis = contrast / np.array([2 * sqrt(z[i] * z[j]) for i, j in PAIRS])
    np.testing.assert_allclose(abs(vis), 1, atol=1e-10, rtol=0)
    assert min(abs(contrast[:2])) > 0.008
    assert 0 < sum(z[:3]) <= 1 + 1e-12 and min(z[:3]) > 0
    # The two unused levels stay empty under a complete block.
    return (
        vis[:2],
        z[:3],
        dict(
            moving=moving,
            blocks=blocks,
            marks=4 * blocks,
            proposal_probabilities=settings,
            adjusted_rates=raw.tolist(),
            matched_prefix=float(sum(z[:3])),
            phase_at_1_given_work=float(raw[0] / sum(raw[:5])),
        ),
    )


def predict(matrix, pop, reference, count, low, high, theta, extra=0):
    relative = reference * np.exp(-1j * np.array([low, high]) * (4 * count + extra))
    relative[1] *= np.exp(1j * count * theta)
    v = np.r_[1, relative] * np.sqrt(pop)
    z = list(pop)
    for i, j in PAIRS:
        coh = 2 * v[j] * v[i].conjugate()
        z.extend([coh.real, coh.imag])
    return matrix @ z


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    calibration_data = return_calibration.verify()
    link = calibration_data["angle"]
    high = calibration_data["clock_step"]
    low = -moving_dial.verify()["panels"][0]["inferred"]["angle"]
    assert abs(low - 1 / 16) < 1e-10 and abs(high - d.GAMMA / 16) < 1e-10
    assert abs(link - 5 / 18) < 1e-10
    for moving in (False, True):
        action = central.branch_matrix(graph, moving)
        assert np.linalg.norm(action - np.diag(np.diag(action))) < 1e-12
    assert np.linalg.norm(d.OPENING[[2, 4]]) < 1e-12
    matrix = calibration(graph)
    tolerance = bound(matrix)
    base, start, zero = read(graph, matrix, False, 0)
    readings = []
    one = {}
    for count in (1, 2, 4):
        for moving in (False, True):
            vis, populations, row = read(graph, matrix, moving, count)
            if count == 1:
                one[moving] = populations
            else:
                # Hold out all twenty rates at this length. Use only populations
                # from one block, the zero phases and separate gap and link data.
                predicted_pop = start * (one[moving] / start) ** count
                forecast = predict(
                    matrix, predicted_pop, base, count, low, high, link * int(moving)
                )
                np.testing.assert_allclose(
                    forecast, row["adjusted_rates"], atol=1e-13, rtol=0
                )
                row["predicted_phase0"] = float(forecast[0] / sum(forecast[:5]))
                alias = predict(
                    matrix,
                    predicted_pop,
                    base,
                    count,
                    low,
                    high,
                    link * int(moving),
                    2 * np.pi / low,
                )
                row["extra_low_period_phase0"] = float(alias[0] / sum(alias[:5]))
                assert np.max(abs(alias - forecast)) > 1e-8
            raw = vis / base
            fringe = raw * np.exp(-1j * np.array([0, link * count * int(moving)]))
            target = np.exp(-1j * np.array([low, high]) * 4 * count)
            np.testing.assert_allclose(fringe, target, atol=1e-10, rtol=0)
            if moving:
                assert abs(raw[1] - target[1]) > 0.2
            readings.append(
                dict(
                    **row,
                    raw_angles=np.angle(raw).tolist(),
                    corrected_angles=np.angle(fringe).tolist(),
                )
            )
    return dict(
        low=low,
        high=high,
        link=link,
        calibration_matrix=matrix.tolist(),
        rows_fitted=KEEP,
        rows_held=HELD,
        tolerance=tolerance,
        aliases=alias_test(),
        zero=zero,
        readings=readings,
    )


def verify():
    result = collect()
    stored = json.loads(RECEIPT.read_text())
    if not same(result, stored):
        raise ValueError("Two-frequency readings changed")
    eps = result["tolerance"]["absolute_input_error"]
    np.testing.assert_allclose(
        result["calibration_matrix"], stored["calibration_matrix"], atol=eps, rtol=0
    )
    for row, ref in zip(
        [result["zero"], *result["readings"]],
        [stored["zero"], *stored["readings"]],
        strict=True,
    ):
        np.testing.assert_allclose(
            row["adjusted_rates"], ref["adjusted_rates"], atol=eps, rtol=0
        )
        for a, b in zip(
            row["proposal_probabilities"], ref["proposal_probabilities"], strict=True
        ):
            if abs(a / b - 1) > 1e-11:
                raise ValueError("Rare proposal probability changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
