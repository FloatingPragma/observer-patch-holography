"""Test a Gibbs identification against independently generated native sharp-load records."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import logsumexp, softmax
from scipy.stats import beta
from scipy.stats.contingency import odds_ratio

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "regional-insertion-records.npz"
OUT = HERE / "native-entropy-reference.json"


def census(records, mask, slot):
    x = records[mask, :, slot].astype(int)
    return np.bincount(3 * x[:, 0] + x[:, 1], minlength=9).reshape(3, 3)


def finite(x):
    return round(float(x), 8) if np.isfinite(x) else None


def slopes(count):
    result = []
    for i in range(2):
        for j in range(2):
            ratio = odds_ratio(count[i : i + 2, j : j + 2])
            ci = ratio.confidence_interval(confidence_level=1 - 0.01 / 16)
            with np.errstate(divide="ignore"):
                result.append(
                    {
                        "low_loads": [i, j],
                        "beta_conditional_estimate": finite(
                            np.log(ratio.statistic) / 16
                        ),
                        "beta_joint_99_percent_CI": [
                            finite(np.log(ci.low) / 16),
                            finite(np.log(ci.high) / 16),
                        ],
                    }
                )
    return result


def held_out_on_seven_words(train, test, fix_zero=False):
    words = [(i, j) for i in range(3) for j in range(3) if abs(i - j) < 2]
    f = np.array(
        [
            [int(i == 1), int(i == 2), int(j == 1), int(j == 2), -8 * (i - j) ** 2]
            for i, j in words
        ]
    )
    if fix_zero:
        f = f[:, :-1]
    counts = np.array([train[i, j] for i, j in words])
    assert counts.sum() == train.sum()

    def loss(x):
        y = f @ x
        return logsumexp(y) - counts @ y / counts.sum(), f.T @ (
            softmax(y) - counts / counts.sum()
        )

    fit = minimize(loss, np.zeros(f.shape[1]), jac=True, method="BFGS", tol=1e-10)
    assert np.max(abs(fit.jac)) < 1e-7
    pred = softmax(f @ fit.x)
    panels = []
    for (i, j), p in zip(words, pred):
        k = test[i, j]
        n = test.sum()
        low, hi = (
            beta.ppf(0.01 / 14, k, n - k + 1),
            beta.ppf(1 - 0.01 / 14, k + 1, n - k),
        )
        panels.append(
            {
                "word": [i, j],
                "predicted": finite(p),
                "held_out_count": int(k),
                "held_out_fraction": finite(k / n),
                "joint_99_percent_CI": [finite(low), finite(hi)],
                "prediction_inside_interval": bool(low <= p <= hi),
            }
        )
    return {
        "training_beta_per_contrast_energy": 0.0 if fix_zero else finite(fit.x[-1]),
        "training_records": int(train.sum()),
        "held_out_records": int(test.sum()),
        "predictions": panels,
    }


def measure():
    with np.load(SOURCE, allow_pickle=False) as d:
        r, p = d["rows"], d["ports"]
        a, b = r[:, 0, 4 + p[0]], r[:, 1, 4 + p[1]]
        assert (
            np.array_equal(a >> 4, b >> 4)
            and np.array_equal(a & 3, (b >> 2) & 3)
            and np.array_equal(b & 3, (a >> 2) & 3)
        )
        enrolled = (a >> 4) < 2
        tables = {}
        for name, m in (("enrolled", enrolled), ("unenrolled", ~enrolled)):
            for cut, slot in (("initial", 0), ("terminal", 1)):
                c = census(r, m, slot)
                tables[name + "_" + cut] = {
                    "counts": c.tolist(),
                    "four_rectangles": slopes(c),
                }
        train = np.arange(len(r)) < len(r) // 2
        return {
            "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
            "owner_stations": d["owners"].tolist(),
            "sphere_observers": 80,
            "native_release_count": len(r),
            "null_CI_endpoint": "unbounded",
            "hypothesis": "Independent one-site weights times exp(-8 beta (i-j)^2), on the nine ordered sharp-load outcomes.",
            "four_native_censuses": tables,
            "zero_slope_seven_word_control": held_out_on_seven_words(
                census(r, train & enrolled, 1),
                census(r, ~train & enrolled, 1),
                fix_zero=True,
            ),
            "terminal_enrolled_after_excluding_contrast_two": held_out_on_seven_words(
                census(r, train & enrolled, 1), census(r, ~train & enrolled, 1)
            ),
        }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = measure()
    if args.verify:
        if result != json.loads(OUT.read_bytes()):
            raise ValueError("Native odds and intervals changed")
        print(
            "Verified 8192 native two-station releases and the held-out seven-word model."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
