"""Exterior contrasts and spatial power from signed observer records only."""

from hashlib import sha256
import cmath
import json
import math
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def read():
    data = json.loads((HERE / "records.json").read_text())
    priors = HERE.parent / "pair_response/readings.json"
    source = json.loads(priors.read_text())
    assert data["source_sha256"] == sha256(priors.read_bytes()).hexdigest()
    assert (
        data["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    assert data["manifest_sha256"] == source["manifest_sha256"]
    assert data["divisions"] == source["divisions"] == 10**12 and data["wait"] == 11
    return data, source


def profiles(seams):
    E = len(seams)
    V = max(map(max, seams)) + 1
    assert (V, E) == (80, 105)
    D = np.zeros((E, V))
    for j, (x, y) in enumerate(seams):
        D[j, x], D[j, y] = 1, -1
    degree = (D**2).sum(axis=0)
    assert min(degree) > 0
    root = degree**-0.5
    L = (D.T @ D) * root[:, None] * root
    vals, U = np.linalg.eigh(L)
    assert abs(vals[0]) < 1e-12 and vals[1] > 0.0001
    assert min(np.diff(vals)) > 0.001
    modes = U[:, 1:] * root[:, None]
    lambdas = vals[1:]
    freq = np.arccos(np.clip(1 - lambdas, -1, 1))
    corr = (modes[np.array(seams)[:, 0]] * modes[np.array(seams)[:, 1]]).sum(axis=0) * 2
    assert np.max(abs(corr - np.cos(freq))) < 1e-10
    groups = [
        np.where(np.minimum(3, np.floor(4 * freq / np.pi)) == i)[0] for i in range(4)
    ]
    assert all(len(g) > 0 for g in groups)
    # Exact bond average, tested on all profiles with no choice of location.
    x, y = [modes[v] for v in np.array(seams).T]
    universal = np.sum((x + y) ** 2, axis=0) / (2 * np.sum(x * x + y * y, axis=0))
    assert max(abs(universal - np.cos(freq / 2) ** 2)) < 1e-11
    print(
        "frequency ranges",
        [
            (len(g), round(float(freq[g[0]]), 6), round(float(freq[g[-1]]), 6))
            for g in groups
        ],
    )
    return D, modes, lambdas, groups


def run(data, source):
    d = data["divisions"]
    N = data["wait"]
    D, modes, lambdas, groups = profiles(data["seams"])
    slopes = D @ modes

    def contrast(pair):
        return complex(*(2 * x / d - 1 for x in pair))

    gains = [
        2 * cmath.phase(contrast(row)) / 3 for row in source["first_tick_isolated"]
    ]
    impulses = source["one_source_field_by_tick_receiver_source"][:N]
    assert np.ptp(gains) < 1e-11
    all_banks = []
    worst = {
        k: 0
        for k in (
            "charge",
            "hit",
            "mixed",
            "profile",
            "omission",
            "exterior",
            "reference",
            "residual",
            "inferred_profile",
        )
    }
    point = []
    assert len(data["banks"]) == 2
    for bank in data["banks"]:
        results = []
        assert len(bank["targets"]) == 3
        for i, item in enumerate(bank["targets"]):
            target = data["targets"][i]
            a, b = target["owners"]
            assert [a, b] == data["seams"][target["seam"]]
            p = np.array(target["position"]) / d
            assert abs(p.sum() - 1) < 1e-12 and min(p) > 0
            radius = math.sqrt(p[0] * p[1])
            shape = p[0] * modes[a] + p[1] * modes[b]
            reference = np.sum(modes[bank["compensators"][i]], axis=0)
            assert len(set(bank["compensators"][i])) == 3
            assert abs(contrast(item["target_hit"])) > 0.8
            # Forecast only from the independent location and scale calibrations.
            denominator = p[0] * modes[a] ** 2 + p[1] * modes[b] ** 2
            prediction = [sum(shape[g] ** 2) / sum(denominator[g]) for g in groups]
            removed = item["removed"]

            def power(row):
                signed = (np.array(row["signed"]) - removed["signed"]) / d
                return (reference - signed @ slopes) / 3

            full = power(item["untagged"])
            left, right = map(power, item["sharp"])
            worst["charge"] = max(
                worst["charge"],
                max(abs(full - shape)),
                max(abs(left - modes[a])),
                max(abs(right - modes[b])),
            )
            inclusive = p[0] * left**2 + p[1] * right**2
            posterior = np.array(
                [[sum(full[g] ** 2), sum(inclusive[g])] for g in groups]
            )
            ratio = posterior[:, 0] / posterior[:, 1]
            worst["profile"] = max(worst["profile"], max(abs(ratio - prediction)))
            assert np.min(posterior[:, 1]) > 0.047
            assert (
                np.max(abs(inclusive - full**2 - radius**2 * (left - right) ** 2))
                < 1e-11
            )
            assert ratio[1] > 0.6 and ratio[2] < 0.4 and np.max(np.diff(ratio)) < -0.05
            assert min(inclusive) > 3e-6
            residual = [sum(full[g] ** 2) / sum(shape[g] ** 2) for g in groups]
            worst["residual"] = max(
                worst["residual"], max(abs(x - 1) for x in residual)
            )
            alternate = modes.mean(axis=0)

            def bands(offset, split):
                return np.array(
                    [
                        sum((full[g] - offset[g]) ** 2)
                        / sum(
                            p[0] * (left[g] - offset[g]) ** 2
                            + p[1] * (right[g] - offset[g]) ** 2
                        )
                        for g in split
                    ]
                )

            centered = bands(alternate, groups)
            worst["reference"] = max(worst["reference"], max(abs(ratio - centered)))
            equal = bands(alternate * 0, np.array_split(np.arange(len(inclusive)), 4))
            assert max(np.diff(equal)) < 0 and equal[1] > 0.5 > equal[2]
            individual = full**2 / inclusive
            reversals = np.count_nonzero(np.diff(individual) > 1e-8)
            first = np.arccos(1 - lambdas[np.flatnonzero(individual < 0.5)[0]]) * radius
            print(
                "upward individual steps",
                reversals,
                "first individual below half at qR",
                round(float(first), 6),
            )
            assert reversals > 0
            results.append(posterior)
            print(i, "radius", radius, "power", np.round(ratio, 7))
            # Longitudinal response to the initial charge and subsequent transfer.
            source_gradient = slopes @ ((reference - 3 * shape) / lambdas)
            kick = slopes @ (3 * (modes[a] - modes[b]) / lambdas)
            for j, probe in enumerate(data["targets"]):
                if j == i:
                    continue
                s = probe["seam"]
                unit = gains[j]
                direct = contrast(removed["outside"][j])
                observed = contrast(item["untagged"]["outside"][j])
                sharp = [contrast(c["outside"][j]) for c in item["sharp"]]
                mixed = sum(w * z for w, z in zip(p, sharp, strict=True))
                # Only the exterior pair results enter this estimate of
                # the two-site probability. The support is known separately.
                assert abs(sharp[1] - sharp[0]) > 0.065
                inferred = (observed - sharp[0]) / (sharp[1] - sharp[0])
                worst["exterior"] = max(worst["exterior"], abs(inferred - p[1]))
                alternative = modes[a] + inferred.real * (modes[b] - modes[a])
                recovered = (1 - inferred.real) * modes[a] ** 2 + inferred.real * modes[
                    b
                ] ** 2
                indirect = [
                    sum(alternative[g] ** 2) / sum(recovered[g]) for g in groups
                ]
                worst["inferred_profile"] = max(
                    worst["inferred_profile"], max(abs(indirect - ratio))
                )
                chi = unit * sum(row[j][i] for row in impulses) / d
                static = unit * N * source_gradient[s]
                transient = chi - unit * N * kick[s]
                # Predict both sharp branches, retaining every spectator.
                model = [
                    direct
                    * cmath.exp(1j * (static + p[1] * transient + (bit - p[1]) * chi))
                    for bit in (0, 1)
                ]
                forecast = sum(w * z for w, z in zip(p, model, strict=True))
                worst["hit"] = max(
                    worst["hit"],
                    abs(forecast - observed),
                    *(abs(x - y) for x, y in zip(model, sharp, strict=True)),
                )
                point.extend(abs(x - observed) for x in sharp)
                worst["mixed"] = max(worst["mixed"], abs(mixed - observed))
                clipped = shape.copy()
                top = np.concatenate(groups[2:])
                clipped[top] = 0
                test = slopes[s] @ (3 * (shape - clipped) / lambdas)
                worst["omission"] = max(
                    worst["omission"],
                    abs(forecast * (cmath.exp(1j * N * unit * test) - 1)),
                )
        pooled = np.sum(results, axis=0)
        print("pooled", pooled[:, 0] / pooled[:, 1])
        all_banks.append(np.asarray(results))
    print("reference discrepancy", np.max(abs(all_banks[0] - all_banks[1])))
    print("min point distance", min(point), "max point", max(point))
    print({k: float(v) for k, v in worst.items()})
    assert min(point) > 0.0329
    assert max(worst["charge"], worst["profile"], worst["mixed"]) < 2e-12
    assert worst["hit"] < 8e-12 and worst["omission"] > 0.07
    assert worst["exterior"] < 5e-11 and worst["inferred_profile"] < 2e-10
    assert worst["reference"] < 0.007 and worst["residual"] < 2e-10
    assert np.max(abs(all_banks[0] - all_banks[1])) < 1e-12
    return all_banks, worst


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run(*read())
