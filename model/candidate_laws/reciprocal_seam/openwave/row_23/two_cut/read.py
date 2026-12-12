"""Recover spatially resolved prices from charge clicks and held visitor trials."""

from hashlib import sha256
from pathlib import Path
import json
import numpy as np

HERE = Path(__file__).parent
X = np.array([1, -1])
DIR = np.outer(X, X)
WEIGHTS = np.array([[1, 1], [1, -1]]) / np.sqrt(2)


def spatial(matrix):
    return np.einsum("ki,tij,kj->tk", WEIGHTS, matrix, WEIGHTS)


def predict(trial, unit, rates):
    # Quarter-turn charge controls alone. Hold out all visitor prices.
    c = np.array(trial["quarter"]).reshape(2, 2, 256, 2) / unit
    q = spatial((c[:, 0] - c[:, 1]).transpose(1, 0, 2) * DIR / (-12))
    bank = np.lib.stride_tricks.sliding_window_view(q[:, 0], 128)
    _, sigma, v = np.linalg.svd(bank, full_matrices=False)
    rank = np.count_nonzero(sigma > 1e-9)
    assert rank == 12 and sigma[rank - 1] > 0.01 and sigma[rank] < 1e-11
    basis = v[:rank].T
    shift = np.linalg.lstsq(basis[:-1], basis[1:], rcond=None)[0]
    roots = np.linalg.eigvals(shift)
    assert np.max(abs(abs(roots) - 1)) < 1e-9
    gaps = np.sort(np.angle(roots[roots.imag > 0]))
    fit = np.sin(np.outer(np.arange(1, 257), gaps))
    a = np.linalg.lstsq(fit, q, rcond=None)[0]
    assert np.max(abs(fit @ a - q)) < 1e-10

    def lines(s):
        return np.sin(gaps)[:, None] * a / (2 * (np.cosh(s) - np.cos(gaps))[:, None])

    return gaps, lines(0), np.array([lines(r).sum(axis=0) for r in rates])


def derivative(durations, orders):
    phase = np.array(durations)[:, None] * np.arange(1, orders + 1) / 18
    matrix = np.hstack([np.cos(phase) - 1, np.sin(phase)])
    slope = np.arange(1, orders + 1) / 18
    return np.linalg.solve(matrix.T, np.r_[np.zeros(orders), slope])


def read(trial, unit, rates, n):
    assert not any(trial["mark_and_idle"])
    p = np.array(trial["initial"]) / unit
    assert min(p) >= 0 and abs(sum(p) - 1) < 1e-10 and abs(p[0] - p[2]) < 1e-10
    radius = np.sqrt(p[0] + p[2])
    gaps, lines, forecast = predict(trial, unit, rates)
    static = lines.sum(axis=0)
    weight = np.exp(-np.outer(rates, np.arange(1, n + 1))).sum(axis=1)
    baseline = np.array(trial["baseline"]) / unit
    assert [(v["writer"], v["duration"]) for v in trial["visits"]] == [
        (0, 1),
        (0, 2),
        (1, 1),
        (1, 2),
    ]
    means = np.array([v["means"] for v in trial["visits"]]) / unit
    visits = (means - baseline).reshape(2, 2, len(rates), 2)
    kernel = (
        np.einsum("n,inmj->mij", derivative([1, 2], 1), visits)
        * 9
        * DIR
        * weight[:, None, None]
    )
    observed = spatial(kernel)
    joined = (np.array(trial["joint"]) - trial["joint_base"]) / unit
    direct = derivative([3, 6, 9, 12], 2) @ joined * weight * 9 / 2
    err = float(np.max(abs(observed - forecast)))
    joint_err = float(np.max(abs(direct - observed[:, 0])))
    assert err < 1e-6 and joint_err < 1e-6
    a, b = [list(rates).index(s) for s in (0.1, 0.75)]
    det = float(np.linalg.det(observed[[a, b]]))
    assert det < -0.00001 and observed[a, 0] < 0 < observed[a, 1]
    # The two lattice gradients have equal norm and opposite adjacent products.
    # Interpolate with the cosine of the relative phase. No new mode is claimed.
    k2 = 2 * observed[:, 0] / (observed[:, 0] - observed[:, 1])
    half = [np.sqrt(k) if 0 < k <= 4 else None for k in k2]
    i, j = [list(rates).index(s) for s in (0.04, 0.05)]
    slow_half = 2 * np.arcsinh(np.sin(gaps[0] / 2))
    assert rates[i] < slow_half < rates[j]
    assert observed[i, 0] < static[0] / 2 < observed[j, 0]
    # The fast lines cannot move the broad crossing outside the two held rates.
    bound = sum(abs(lines[1:, 0]))
    assert (
        max(forecast[i, 0] - static[0] / 2, static[0] / 2 - forecast[j, 0]) < -2 * bound
    )
    return dict(
        order=trial["order"],
        radius=radius,
        elastic_half=np.sqrt(2 * (1 - 1 / np.sqrt(2))) / radius,
        bright=gaps.tolist(),
        static_contributions=lines.tolist(),
        static=static.tolist(),
        slow_half=slow_half,
        other_bound=bound,
        held_max=err,
        joined_max=joint_err,
        determinant=det,
        price=observed.tolist(),
        forecast=forecast.tolist(),
        matrix=kernel.tolist(),
        joined=direct.tolist(),
        spatial_half=half,
    )


def run(doc):
    assert (
        doc["manifest"]
        == "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
    )
    assert (
        doc["sphere"]
        == "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
    )
    assert doc["design"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    assert doc["horizon"] == 1024 and doc["unit"] == 10**13
    for item in doc["ledger"]:
        F = np.array(item["F"])
        assert np.array_equal(np.array(item["shifted"]) - F, np.diag(X))
        assert np.array_equal(np.array(item["joined"]) - F, -np.ones(2))
        assert np.max(abs((2 * X * F + 1) / 18 - item["prices"])) < 1e-12
        assert abs((2 - 2 * sum(F)) / 18 - item["joint_price"]) < 1e-12
    assert [t["order"] for t in doc["trials"]] == [[0, 1], [1, 0]]
    rates = np.array(doc["rise"])
    trials = [read(t, doc["unit"], rates, doc["horizon"]) for t in doc["trials"]]
    return dict(rise=doc["rise"], trials=trials)


def tidy(v):
    if isinstance(v, list):
        return [tidy(x) for x in v]
    if isinstance(v, dict):
        return {k: tidy(x) for k, x in v.items()}
    if isinstance(v, (float, np.floating)):
        return round(float(v), 12)
    return v


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(
        json.dumps(
            tidy(run(json.loads((HERE / "records.json").read_bytes()))), indent=2
        )
    )
