"""Check every projected source shape against the released ACT-only lensing bands."""

from hashlib import sha256
import json
from math import fsum, isclose, pi, sqrt
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data/act_lensing"


def table(name):
    with (DATA / name).open() as stream:
        return [
            [float(q) for q in line.split()]
            for line in stream
            if line.strip() and not line.lstrip().startswith("#")
        ]


def dot(a, b):
    return fsum(x * y for x, y in zip(a, b, strict=True))


def cholesky(matrix):
    n = len(matrix)
    lower = [[0.0] * n for _ in matrix]
    for i in range(n):
        for j in range(i + 1):
            value = matrix[i][j] - dot(lower[i][:j], lower[j][:j])
            lower[i][j] = sqrt(value) if i == j else value / lower[j][j]
    return lower


def whiten(lower, values):
    result = []
    for i, value in enumerate(values):
        result.append((value - dot(lower[i][:i], result)) / lower[i][i])
    return result


def fit(data, lower, template, receipt):
    x = whiten(lower, template)
    amplitude = max(0, dot(data, x) / dot(x, x))
    squared = fsum((y - amplitude * t) ** 2 for y, t in zip(data, x, strict=True))
    assert isclose(amplitude, receipt["amplitude"], rel_tol=2e-10, abs_tol=1e-22)
    assert isclose(squared, receipt["covariance_distance"], rel_tol=2e-10, abs_tol=1e-9)
    return squared


def main():
    results = json.loads((DATA / "results.json").read_bytes())
    official = json.loads((DATA / "provenance.json").read_bytes())["members"]
    source_files = (
        "clkk_bandpowers_act.txt",
        "covmat_act_cmbmarg.txt",
        "binning_matrix_act.txt",
        "cosmo2017_10K_acc3_lenspotentialCls.dat",
    )
    for name in source_files:
        record = next(v for v in official.values() if v["file"] == name)
        assert sha256((DATA / name).read_bytes()).hexdigest() == record["sha256"]
    obs = [r[0] for r in table(source_files[0])[2:-6]]
    assert len(obs) == 10 and obs == results["ACT"]["observed"]
    hartlap = (792 - len(obs) - 2) / (792 - 1)
    covariance = [
        [v / hartlap for v in row[2:-6]] for row in table(source_files[1])[2:-6]
    ]
    lower = cholesky(covariance)
    observed = whiten(lower, obs)
    bins = table(source_files[2])[2:-6]
    fiducial = [0.0] * len(bins[0])
    for row in table(source_files[3]):
        ell = int(row[0])
        if ell < len(fiducial):
            fiducial[ell] = row[5] * pi / 2
    reference = fit(
        observed,
        lower,
        [dot(row, fiducial) for row in bins],
        results["ACT"]["reference_fit"],
    )
    minima = {}
    assert len(results["models"]) == 14
    for branch in ("growth", "frozen"):
        values = []
        for settings in results["models"].values():
            source = settings["branches"][branch]
            values.append(
                fit(
                    observed,
                    lower,
                    source["mean_calibrated_prediction"],
                    source["free_amplitude_fit"],
                )
            )
        minima[branch] = min(values)
    print(
        json.dumps(
            dict(
                ACT_bins=len(obs),
                pool_settings=14,
                reference_squared_distance=reference,
                least_free_amplitude_squared_distance=minima,
            ),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
