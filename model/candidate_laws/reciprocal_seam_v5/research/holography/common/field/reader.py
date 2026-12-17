"""Linear field response using only the opening observations and instrument calibration."""

import argparse
import json
from math import log, sqrt

import numpy as np

from .check import HERE, C, N, compare, reg
from .menu import effects, menu, real


def rounded(x):
    return np.round(x, 9).tolist()


def read(which):
    return json.loads((HERE / (which + ".json")).read_text())


def estimate():
    openings = read("opening")
    assert openings["manifest"] == compare.PIN and openings["design"] == compare.digest(
        HERE / "PLAN.md"
    )
    P = np.array(openings["counts"]) / openings["shots"]
    A = np.vstack([effects(False), real(np.eye(N))])
    s = np.linalg.svd(A, compute_uv=False)
    inv = np.linalg.pinv(A)
    assert s[-1] > 1e-5 and np.linalg.norm(inv @ A - np.eye(225)) < 1e-8
    B = effects(True)
    T = effects(True, control=True)
    names = reg()[0]
    c = names.index(C)
    i = names.index(1119)
    Q = np.zeros((N, N), complex)
    Q[c, c] = Q[i, i] = 1
    chi = real(Q) - 2 * B[-1]
    W = np.vstack([B, T, chi]) @ inv
    n = len(B)
    eps = sqrt(log(2 * 8192 / 0.001) / (2 * openings["shots"]))
    y = np.column_stack([P, np.ones(len(P))]) @ W.T
    radius = eps * np.linalg.norm(W[:, :-1], axis=1) + 1e-7
    assert len(P) * (len(A) + len(W)) <= 8192
    return {
        "training": compare.digest(HERE / "opening.json"),
        "manifest": compare.PIN,
        "sigma_min": rounded(s[-1]),
        "risk": 0.001,
        "bound": rounded(radius[:n]),
        "prediction": rounded(y[:, :n]),
        "no_question": rounded(y[:, n : 2 * n]),
        "no_question_bound": rounded(radius[n : 2 * n]),
        "opening_current": rounded(y[:, -1]),
        "current_radius": rounded(radius[-1]),
        "epsilon": rounded(eps),
    }


def assess():
    held = read("held")
    forecast = read("forecast")
    assert (
        held["training"]
        == forecast["training"]
        == compare.digest(HERE / "opening.json")
    )
    assert held["forecast"] == compare.digest(HERE / "forecast.json")
    observed = np.array(held["counts"]) / held["shots"]
    expected = np.array(forecast["prediction"])
    allowance = np.array(forecast["bound"]) + forecast["epsilon"] + 1e-8
    err = abs(expected - observed)
    assert (err <= allowance).all()
    control = np.array(forecast["no_question"])
    mark = np.array([t > 0 for _, _, _, t in menu(True)])
    skip = (
        abs(control - observed)
        > np.array(forecast["no_question_bound"]) + forecast["epsilon"] + 1e-8
    )
    perm = np.arange(expected.shape[1])
    for g in [0, 1]:
        for n in [41, 73, 132, 9, 43]:
            sel = [j for j, (k, m, _, _) in enumerate(menu(True)) if (k, m) == (g, n)]
            perm[sel] = np.roll(sel, 1)
    wrong = abs(observed - expected[:, perm]) > allowance[perm]
    assert skip[:, mark].any() and wrong.any()
    keys = held["keys"]
    ids = [keys.index(n) for n in ["plus", "minus"]]
    direction = np.array(forecast["opening_current"])[ids]
    assert max(abs(direction - np.array([1, -1]))) < forecast["current_radius"] + 1e-8
    assert max(abs(observed[ids, -1] - np.array([0, 1]))) < forecast["epsilon"]
    witness = (
        np.array(read("opening")["counts"])[
            [keys.index("flat"), keys.index("uniform_mixture")], -1
        ]
        / held["shots"]
    )
    assert max(abs(witness - [7 / 60, 1 / 15])) < forecast["epsilon"]
    return {
        "opening": held["training"],
        "forecast": held["forecast"],
        "held": compare.digest(HERE / "held.json"),
        "settings_per_opening": len(menu(False)),
        "panels": len(keys),
        "total_tests": int(err.size),
        "max_error": rounded(err.max()),
        "max_allowance": rounded(allowance.max()),
        "max_fraction": rounded((err / allowance).max()),
        "no_question_misses": int(skip[:, mark].sum()),
        "question_tests": len(keys) * int(mark.sum()),
        "shift_detector_misses": int(wrong.sum()),
        "shift_tests": len(keys) * (len(perm) - 1),
        "opposite_exchange_contrasts": rounded(direction),
        "exchange_radius": forecast["current_radius"],
        "opposite_terminal": rounded(observed[ids, -1]),
        "one_question_flat_mixed": rounded(witness),
        "response_risk": 0.001,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=("forecast", "results"))
    parser.add_argument("--check", action="store_true")
    opts = parser.parse_args()
    res = estimate() if opts.stage == "forecast" else assess()
    text = json.dumps(res, indent=2) + "\n"
    if opts.check:
        assert (HERE / (opts.stage + ".json")).read_text() == text
        print(opts.stage, "verified")
    else:
        print(text, end="")
