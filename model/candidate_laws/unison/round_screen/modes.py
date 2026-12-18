"""Launch selectivity and the finite error of replacing shell projectors by P_l."""

import argparse
import json
from math import comb
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_legendre

from . import bands, latitude, receive

OUTPUT = Path(__file__).with_suffix(".json")


def harmonic_check(surface, k, v, site):
    w = surface.area / surface.area.sum()
    root = np.sqrt(w)
    dots = np.clip(surface.xyz @ surface.xyz.T, -1, 1)
    shells, kernels = [], []
    for degree, g in enumerate(bands.groups()):
        F = v[:, g]
        d = F.shape[1]
        graph = F @ F.T
        P = eval_legendre(degree, dots)
        measure = d * root[:, None] * root
        target = measure * P
        n = len(w)
        values, U = eigh(target, subset_by_index=(n - d, n - 1))
        if values.min() <= 0 or abs(target - (U * values) @ U.T).max() > 1e-10:
            raise ValueError("sampled harmonic rank")
        kernel = graph / measure
        kernels.append(kernel)
        mass = graph[site, site]
        branches = []
        cuts = 1 + np.flatnonzero(np.diff(k[g]) > 1e-8)
        for group in np.split(np.arange(g.start, g.stop), cuts):
            theta = 2 * np.arcsin(bands.H * np.sqrt(k[group]) / 2)
            branches.append(
                dict(
                    multiplicity=len(group),
                    k=float(k[group].mean()),
                    predicted=float(
                        theta.mean() * surface.radius / (bands.H * bands.SPEED)
                    ),
                    within_shell_fraction=float(np.sum(v[site, group] ** 2) / mass),
                )
            )
        shape = kernel[:, site] / kernel[site, site]
        shells.append(
            dict(
                degree=degree,
                launch_fraction=float(mass),
                ordinary_fraction=float(d * w[site]),
                branches=branches,
                principal_sine=float(np.linalg.norm(F - U @ (U.T @ F), 2)),
                relative_to_graph=float(np.linalg.norm(target - graph) / np.sqrt(d)),
                max_kernel_error=float(abs(kernel - P).max()),
                zonal_rms=float(np.sqrt(w @ (shape - P[:, site]) ** 2)),
            )
        )
    return shells, np.stack(kernels)


def response(surface, v, site, tape):
    """Unadjusted rate reports. A separate pulse-shape estimate at the first pass."""
    rates = tape["rate"][:, :, 1]
    pulse = tape["rate"][:, :, 3]
    if np.count_nonzero(pulse) != 1 or pulse[0, site] == 0:
        raise ValueError("not the single axial preparation")
    w = surface.area / surface.area.sum()
    cosine = np.clip(surface.xyz @ surface.xyz[site], -1, 1)
    result = []
    for ell, group in enumerate(bands.groups()):
        F = v[:, group]
        ray = F[site] * pulse[0, site]
        data = rates @ F
        tone, miss = bands.tone(data @ ray / (ray @ ray))
        # An ordinary zonal test on all corner rates. No graph eigenvectors
        # enter this alternative, even to suppress out-of-band noise.
        P = eval_legendre(ell, cosine)
        zonal = np.sqrt(w) * P
        direct, error = bands.tone(rates @ zonal / (pulse[0, site] * zonal[site]))
        reading = (F @ data[0]) / np.sqrt(w)
        shape = reading / reading[site]
        parallel = (data[0] @ ray) ** 2 / ((ray @ ray) * (data[0] @ data[0]))
        result.append(
            dict(
                frequency=float(tone * surface.radius / (bands.H * bands.SPEED)),
                held_relative_rms=miss,
                zonal_frequency=float(
                    direct * surface.radius / (bands.H * bands.SPEED)
                ),
                zonal_held_relative_rms=error,
                first_rate_parallel_fraction=float(parallel),
                first_rate_zonal_rms=float(np.sqrt(w @ (shape - P) ** 2)),
            )
        )
    return result


def product_check(kernels, w, powers, freq, targets):
    """Change angular projection alone. Preserve the same distinct-block products."""
    contractions = (targets * w[:, None] * w).reshape(len(targets), -1)
    graph, ideal = [], []
    for order in (2, 4):
        tuples, weights, _, _ = latitude._table(order)
        terms = powers[:, tuples[:, 0]]
        for i in range(1, order):
            terms = np.cumsum(terms[:-1], axis=0) * powers[i:, tuples[:, i]]
        averages = terms.sum(axis=0) / comb(len(powers), order)
        actual = np.zeros_like(weights)
        # Products are symmetric, so evaluate each multiset of indices once.
        cache = {}
        for i, indexes in enumerate(tuples):
            key = tuple(sorted(indexes))
            if key not in cache:
                value = np.prod(kernels[list(key)], axis=0)
                cache[key] = contractions @ value.ravel()
            for j, (n, ell) in enumerate(latitude.LINES):
                if n == sum(key):
                    actual[i, j] = (order / 2) * (2 * ell + 1) * cache[key][ell]
        graph.append(averages @ actual)
        ideal.append(averages @ weights)
    control = latitude.compare(powers, freq)
    np.testing.assert_allclose(ideal, [control["alpha"], control["beta"]], atol=1e-11)
    n, ell = np.array(latitude.LINES).T
    gain = (n + 1) * (n + 2) - ell * (ell + 1)
    a, b = np.array(graph) - ideal
    return dict(
        alpha_shift=a.tolist(),
        beta_shift=b.tolist(),
        residual_shift=(b - gain * a).tolist(),
    )


def run():
    archive = json.loads(OUTPUT.with_name("bands.json").read_text())
    runs = []
    rows = [x for x in archive["inputs"] if "powers" in x]
    for row in rows:
        log, tape, pair = receive.both(row["seed"])
        if pair != row["receipts"]:
            raise ValueError("different archived instrument")
        if not runs:
            faces = log["faces"]
            site = faces[0][0]
            surface = bands.chart(faces)
            k, v, _ = bands.modes(surface)
            shells, kernels = harmonic_check(surface, k, v, site)
        if log["faces"] != faces:
            raise ValueError("different chart")
        data = response(surface, v, site, tape)
        for pred, saved in zip(data, row["tones"], strict=True):
            for key, value in saved.items():
                np.testing.assert_allclose(pred[key], value, atol=1e-9)
        runs.append(dict(seed=row["seed"], receipts=pair, rates=data))
    area = surface.area / surface.area.sum()
    powers = np.concatenate([r["powers"] for r in rows])
    freq = np.asarray(archive["frequencies"])
    # Keep the scalar trace of every degree but put it entirely on its
    # normalized launch ray. Use the same output projections in both tests.
    rays = kernels[:, :, site]
    zonal = rays[:, :, None] * rays[:, None, :] / (rays**2 @ area)[:, None, None]
    return dict(
        site=site,
        shells=shells,
        runs=runs,
        launch_fraction=sum(r["launch_fraction"] for r in shells),
        products=product_check(kernels, area, powers, freq, kernels),
        ray_only=product_check(zonal, area, powers, freq, kernels),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUTPUT.write_text(text)
    else:
        print(text, end="")
