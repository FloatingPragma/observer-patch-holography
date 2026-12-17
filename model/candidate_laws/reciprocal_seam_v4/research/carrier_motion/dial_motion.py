"""Read one seam after release. Use no intermediate position observations.

The simulated measurements are conditional on holding matter and extending
the written flux to the enrolled field. A fixed common background drops
out of the calibrated first and second moments.
"""

import json
from fractions import Fraction

import numpy as np
from scipy.sparse import csr_matrix

from . import axis_words as w
from . import cell_local
from . import dial_field as d
from . import dial_space as b

EPS = 1e-9
HISTORY = d.w.HERE / "dial_signals.json"


def shifts():
    """Evolve the registered 140 electric alternatives, without site labels."""
    src, sector, _, _ = w.apparatus()
    name = src["holders"]
    cols = [sector.edges.index((name[i], name[j])) for i, j in d.SLOTS[:6]]
    _, c, areas, m, z = d.window()
    C = csr_matrix(c, dtype=float)
    tap = m[np.arange(10) * 3 + np.array(d.READ)]
    x = np.zeros((len(c), len(sector.fluxes)))
    for col, (r, sign) in zip(cols, z[:6], strict=True):
        x[r] = sign * np.array(sector.fluxes)[:, col]
    start = x.copy()
    field = np.zeros((len(areas), x.shape[1]))
    q = []
    for t in range(1, 10):
        field -= C.T @ x / (3 * np.asarray(areas)[:, None])
        x += C @ field / 3
        if t % 3 == 0:
            q.append(tap[:, 1, None] * (x - start)[tap[:, 0]])
    return np.stack(q, axis=1)


def sample():
    src, _, launch, _ = w.apparatus()
    # Transfer the written flux only after the last active visit. The
    # 140 release weights are summed before the decoder receives data.
    wave = shifts()
    recipes = b.load("cell_radius")
    assert json.loads(json.dumps(src)) == recipes["source"]
    arms = np.vstack([np.ones(10) / 10, recipes["six_recipes"]])
    period = w.calibrated_period()
    a = np.linalg.matrix_power(period, 19) @ launch
    counts = []
    for _ in range(5):
        coherent = abs(a.sum(1)) ** 2 / 20
        sharp = arms @ (abs(a[:, :10].T) ** 2)
        P = np.vstack([coherent, sharp])
        assert np.max(abs(P.sum(1) - 1)) < 1e-11
        contrast = np.concatenate([wave, wave**2], axis=1)
        counts.append(P @ contrast.transpose(0, 2, 1))
        a = period @ a
    return {
        "source": src,
        "scope": "Simulated calibrated electric changes and excess second moments on fresh stopped copies. Row zero is the coherent reference, then the equal sharp mixture and six perturbations. Each receiver uses one slot only. These are calculated rates.",
        "dates": [19, 20, 21, 22, 23],
        "stops": [3, 6, 9],
        "panels": [
            {
                "receiver": r["receiver"],
                "slot": r["slot"],
                "readings": np.round(V, 13).tolist(),
            }
            for r, V in zip(
                b.load("dial_field")["receivers"], np.stack(counts, axis=2), strict=True
            )
        ],
    }


def decode(readings, reference):
    table = [
        [Fraction(x) for x in row[:7]] for row in reference["local_electric_shifts"]
    ]
    inv = np.asarray(d.matrix(table, 7).inv(), dtype=float)
    u = np.asarray(readings)
    z = np.concatenate([np.ones((*u.shape[:2], 1)), u], axis=2)
    P = z @ inv.T
    bound = EPS * reference["rank_checks"]["7"]["l1_error_multiplier"] + 1e-10
    if P.min() < -bound or abs(P.sum(2) - 1).max() > bound:
        raise ValueError("Electric readings do not give a probability law")
    return P, bound


def run():
    data = json.loads(HISTORY.read_bytes())
    ref = b.load("dial_field")
    frame = b.load("dial_space")
    old = b.load("cell_local")
    coherent = b.load("cell_space")
    assert (
        data["source"]
        == ref["source"]
        == old["source"]
        == coherent["source"]
        == frame["source"]
    )
    assert data["dates"] == [19, 20, 21, 22, 23] and data["stops"] == [3, 6, 9]
    # Common axes for reporting only. The electric inversions are complete
    # before consulting either of the two earlier forecasts.
    z = np.asarray(frame["panels"][0]["directions"])
    X = b.shape(z, (1 - 2 / np.sqrt(5)) / 3)[:7]
    X -= X.mean(0)
    rad = np.linalg.norm(X, axis=1).max()
    reports = []
    catalogue = []
    for panel, standard in zip(data["panels"], ref["receivers"], strict=True):
        assert (
            panel["receiver"] == standard["receiver"]
            and panel["slot"] == standard["slot"]
        )
        P, bound = decode(panel["readings"], standard)
        Xs = P @ X
        diffs = np.diff(Xs, axis=1)
        lower = np.linalg.svd(diffs[0], compute_uv=False)[-1] - 4 * rad * bound
        changes = (diffs[2::2, 0] - diffs[3::2, 0]) / 2
        span = (
            np.linalg.svd(changes, compute_uv=False)[-1] - 2 * np.sqrt(3) * rad * bound
        )
        assert lower > 0 and span > 0
        held = []
        for a, c in zip(old["panels"], coherent["panels"], strict=True):
            a_err = float(np.max(np.linalg.norm(P[1:] - a["probabilities"], axis=-1)))
            c_err = float(np.max(np.linalg.norm(P[0] - c["probabilities"], axis=-1)))
            if (
                a_err > bound + a["probability_l2_error"]
                or c_err > bound + c["probability_l2_error"]
            ):
                raise ValueError("Incompatible earlier comparison")
            held.append(
                {
                    "receiver": a["observer"],
                    "local_word_max_l2": a_err,
                    "colour_max_l2": c_err,
                }
            )
        reports.append(
            {
                "receiver": panel["receiver"],
                "probability_l1_bound": bound,
                "position_l2_bound": float(rad * bound),
                "third_step_lower": float(lower),
                "third_half_difference_lower": float(span),
                "held": held,
            }
        )
        catalogue.append(P)
    p = catalogue[0]
    return {
        "source": data["source"],
        "scope": "Predictions per matched reference return, with conditional absolute allowance on each local calibrated reading. The electric field runs after the release has been stopped.",
        "slot_error": EPS,
        "receivers": reports,
        "max_l1_between_receivers": float(np.max(np.ptp(catalogue, axis=0).sum(-1))),
        "first_receiver_site_probabilities": p.tolist(),
        "first_receiver_mean_positions": (p @ X).tolist(),
        "first_receiver_mean_steps": np.diff(p @ X, axis=1).tolist(),
        "clock_duration": coherent["match"]["common_time"],
        "four_volumes": [
            cell_local.four_volume(
                row, reports[0]["position_l2_bound"], coherent["match"]["common_time"]
            )
            for row in p @ X
        ],
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            sample() if "--sample" in sys.argv else run(), indent=1, allow_nan=False
        )
    )
