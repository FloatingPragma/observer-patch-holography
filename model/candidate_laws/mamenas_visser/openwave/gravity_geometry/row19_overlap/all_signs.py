"""Read all primary SWAP results and the unconditional exterior work instead of selecting a sign."""

import math

import numpy as np
from workspace import result
from work import SIGNS, HELD, dot_negative, probabilities, turn, signed_axis, clock

PAIRS = [(a, b) for a in range(3) for b in range(3)]
N = 2**25


def geometry(arm, initial_edge=(0, 1), analyzer=(4, 5)):
    gamma, _, _, basis = signed_axis(analyzer)
    law = np.zeros((2, 9, 5, 3))
    init = basis[:, 0]
    for index, (a, b) in enumerate(PAIRS):
        natural = 0.5 if a != b else 0.0
        first = natural if arm == "live" else 1 / 3
        for mark in (0, 1):
            f = first if mark else 1 - first
            for h in range(5):
                w = math.comb(4, h) * natural**h * (1 - natural) ** (4 - h) * f / 9
                frame = np.linalg.matrix_power(turn(initial_edge), mark + h)
                p = dot_negative(frame[:, a], init)
                for i in (0, 1):
                    mid = np.linalg.matrix_power(turn((0, 5)), i) @ init
                    p2 = dot_negative(frame[:, b], mid)
                    for j in (0, 1):
                        out = np.linalg.matrix_power(turn((1, 5)), j) @ mid
                        law[mark, index, h] += (
                            w
                            * (p if i else 1 - p)
                            * (p2 if j else 1 - p2)
                            * probabilities(basis, out)
                        )
    np.testing.assert_allclose(law.sum(), 1, rtol=0, atol=2e-15)
    return law, gamma


def information(c):
    n = c.sum()
    term = []
    for row in c:
        p = row.reshape(3, 3) / row.sum()
        base = p.sum(axis=0)[None, :] * p.sum(axis=1)[:, None]
        ids = p > 0
        term.append(float(np.sum(p[ids] * np.log(p[ids] / base[ids]))))
    return np.array(term), float(np.dot(c.sum(axis=1) / n, term))


def reference_sign_score(c):
    g = np.array(
        [
            [math.log(1.5) if i == j else math.log(0.75) for i, j in PAIRS],
            [math.log(1.5) for ij in PAIRS],
        ]
    )
    assert all(c[1, k] == 0 for k, (a, b) in enumerate(PAIRS) if a == b)
    return float((c * g).sum() / c.sum())


def run():
    rng = np.random.default_rng(19004521)
    calibration = clock((4, 5), rng)
    rows = []
    laws = []
    work_banks = []
    for arm in ("live", "sham"):
        model, g = geometry(arm)
        laws.append(model)
        # Full unselected archive for the source and first mark, separate bank from energy.
        cnt = rng.multinomial(N, model.sum(axis=(2, 3)).ravel()).reshape(2, 9)
        inside, mutual = information(cnt)
        full = rng.multinomial(HELD, model.ravel() / model.sum()).reshape(model.shape)
        final = full.sum(axis=(0, 1, 2))
        work_banks.append(final)
        rows.append(
            dict(
                arm=arm,
                source_counts=cnt.tolist(),
                conditional_information=inside.tolist(),
                empirical_conditional_information=mutual,
                complete_held_energy_counts=full.tolist(),
                held_energy_radians=float(
                    calibration["angle"] * np.dot(SIGNS + 1, final) / HELD
                ),
            )
        )
    exact = math.log(27 / 16) / 3
    charged = reference_sign_score(np.array(rows[0]["source_counts"]))
    wd = math.log(2) * math.sqrt(math.log(2 * 3 / 0.01) / (2 * N))
    assert abs(charged - exact) < wd
    for arm, expected in enumerate((exact, 0.0)):
        p = laws[arm].sum(axis=(2, 3))
        np.testing.assert_allclose(information(p)[1], expected, rtol=0, atol=2e-15)
        np.testing.assert_allclose(p.sum(axis=1), [2 / 3, 1 / 3])
    work = float(
        calibration["angle"] * np.dot(SIGNS, work_banks[0] - work_banks[1]) / HELD
    )
    wp = calibration["angle"] * sum(
        s * np.dot(law.sum(axis=(0, 1, 2)), SIGNS) for s, law in zip((1, -1), laws)
    )
    width = (calibration["angle"] + calibration["radius"]) * 2 * math.sqrt(
        math.log(2 * 3 / 0.01) / HELD
    ) + abs(work / calibration["angle"]) * calibration["radius"]
    assert abs(wp - work) < width
    return dict(
        seed=19004521,
        source_trials=N,
        work_trials=HELD,
        order=["positive", "negative"],
        fine_pair_order=PAIRS,
        rows=rows,
        clock=calibration,
        unsigned_information_nats=exact,
        conditional_by_sign=[0.5 * math.log(9 / 8), math.log(1.5)],
        observed_log_likelihood_gain=charged,
        observed_99=[charged - wd, charged + wd],
        mean_connected_modular_score_at_its_conditional_reference=-exact,
        spectral_work_live_minus_sham=work,
        spectral_work_99=[work - width, work + width],
        spectral_work_prediction=wp,
        erasing_after_service_work_change=0.0,
    )


if __name__ == "__main__":
    result("row19_overlap/all-signs", run())
