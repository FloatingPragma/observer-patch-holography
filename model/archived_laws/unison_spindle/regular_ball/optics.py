"""A common optical lower bound using only the paired electric readings."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import spherical_jn
from scipy.stats import chi2

from ...unison_loom import relativity as kg
from ..wall_balance import power
from ..wall_clock import replication
from . import drive, independent, loop, receiver

TAIL = 0.01 / (137 * 2 * 4)


def factors(cal):
    _, beta, (degree, root, _, B, norm, _, trace) = cal
    result = []
    a = 2 * beta / 3
    for idx in [0, 3]:
        d, q, S = degree[idx], root[idx], trace[idx]

        # Direct norm of the projection functional via the inverse
        # Robin operator for the improved gradient form.
        def b(r):
            return spherical_jn(int(d), q * r) / np.sqrt(norm[idx])

        def adjoint(r):
            return (b(r) + (beta - a) * b(1) * r**d / (d + a)) / q**2

        inverse = quad(lambda r: r * r * b(r) * adjoint(r), 0, 1)[0]
        closed = (1 + (beta - a) * (d + beta) * S / (q * q * (d + a))) / q**2
        np.testing.assert_allclose(inverse, closed, rtol=1e-12)
        wall = (d + a) * S
        weak = q * q * (d + a) / (d + beta)
        if not wall <= weak <= 1 / inverse:
            raise ArithmeticError("invalid common coefficient")
        result.append(
            dict(
                wall=wall,
                any_unit_profile=weak,
                first_projection=1 / inverse,
                gain=B[idx],
                mass_per_power=wall / (2 * B[idx] ** 2),
                free_per_power=d * S / (2 * B[idx] ** 2),
            )
        )
    return result


def read(info, lo, hi, close, coeff):
    n = len(close) - 1
    first = kg.instrument(info)["P"][:, :8]
    second = independent.layout(info)[0]
    raw = (close[:-1] + (lo[1:] + hi[1:]) / 2) / 2
    y = raw @ first
    blank = (close[:-1] - (lo[1:] + hi[1:]) / 2) @ first
    alt = close[:-1] @ second / 2 + lo[1:] @ second / 4 + hi[1:] @ second / 4
    bands = []
    for d, c in enumerate(coeff, 1):
        band = kg.band(d)
        score = (y[:, band] ** 2).sum() / 1.5
        alt_score = np.linalg.norm(alt[:, band]) ** 2 / 1.5
        discrepancy = abs(score - alt_score) / (1 + score)
        if discrepancy > 1e-9:
            raise ArithmeticError("basis-dependent norm")
        noise = (blank[:, band] ** 2).sum() / 6
        df = n * (2 * d + 1)
        p = min(chi2.cdf(noise, df), chi2.sf(noise, df))
        low, high = power.limits(score, df, TAIL)
        if high is None or p < TAIL:
            raise ArithmeticError("meter calibration")
        bounds = 1.5 * np.array([low, high]) / n
        bands.append(
            dict(
                score=score,
                check=discrepancy,
                blank_tail=p,
                mean_power=bounds.tolist(),
                mass_floor=c["mass_per_power"] * bounds[0],
            )
        )
    mass = sum(b["mass_floor"] for b in bands)
    free = sum(
        b["mean_power"][0] * c["free_per_power"]
        for b, c in zip(bands, coeff, strict=True)
    )
    return dict(
        cuts=n,
        bands=bands,
        mass=mass,
        curvature_drop=4 * mass,
        hawking=mass / (8 * np.pi),
        gradient_floor=free,
        boundary_threshold=3 * free,
        corrected_drop=4 * free,
    )


def run(root):
    key, _, _, info, tape = receiver.frozen()
    cal = drive.scales(kg.instrument(info))
    coeff = factors(cal)

    def take(i, y):
        if i["faces"] != info["faces"]:
            raise ValueError("different calibration")
        return read(i, y["lo"], y["hi"], y["close"], coeff)

    cases = {key: dict(panel="selected", **take(info, tape))}
    for panel, name, i, y in loop.receipts():
        cases[name] = dict(panel=panel, **take(i, y))
    check = {}
    for args in replication.tasks(root):
        name, books, i, y, _, _ = replication.deliveries(args)
        cases[name] = dict(panel=args[0].name, **take(i, y))
        check[name] = books, None
    replication.combine(check, lambda rows: len(rows))
    if len(cases) != 137:
        raise ArithmeticError("incomplete history list")
    return dict(tail=TAIL, coefficients=coeff, cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    result = run(parser.parse_args().root)
    (drive.HERE / "optics.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
