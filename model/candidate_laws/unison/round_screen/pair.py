"""Count-96 conditional ordered kernels, preserving all low graph modes."""

import json
from pathlib import Path

import numpy as np
from scipy.special import eval_chebyu, eval_gegenbauer, eval_legendre

from .. import covariance
from . import bands, latitude, quiet, receive, series


def prefix(log, tape, surface):
    system = bands.modes(surface)
    k, y, p, z, d, _ = bands.project(log, tape, surface, system)
    age = series.OFFSET
    if len(p) < age or np.any(tape["rate"][:age, :, 3]):
        raise ValueError("need the complete undriven prefix before launch")
    h = bands.H
    x, v, a, b, c = covariance._prefix(
        k, y[:age], p[:age], z[:age], d[:age], np.array([age]), h, bands.S
    )
    w = np.sqrt(k * (1 - h * h * k / 4))
    G = np.stack([a * w, c, c, b / w], axis=-1).reshape(len(k), 2, 2)
    E = 2 * np.arcsin(h * np.sqrt(k) / 2) * surface.radius / (h * bands.SPEED)
    center = (x[0] ** 2 * w + v[0] ** 2 / w) / 2
    return system[1][:, : len(k)], w, E, G, center


def contractions(surface, V, w, E, G):
    """Per-mode positive, negative and anomalous terms at symmetric Laplace lag one."""
    N = (np.trace(G, axis1=1, axis2=2) - 1) / 2
    M = (G[:, 0, 0] - G[:, 1, 1]) / 2 + 1j * G[:, 0, 1]
    F = V / np.sqrt(surface.area[:, None])
    c = 4 * np.pi * surface.radius * bands.SPEED / (2 * w * bands.CELL)
    positive = c * (1 + N) * np.exp(-E)
    negative = c * N * np.exp(E)
    anomalous = 2 * c * M
    return F, positive, negative, anomalous


def dyads(F, coef):
    return np.stack([(F[:, g] * coef[g]) @ F[:, g].T for g in bands.groups()])


def square(D):
    return np.stack([sum(D[k] * D[n - k] for k in range(n + 1)) for n in range(len(D))])


def ideal(x):
    n = np.arange(bands.SHELLS)[:, None, None]
    return (
        eval_legendre(n, x) * np.exp(-n - 0.5),
        eval_chebyu(n, x) * np.exp(-n - 1),
        2 * eval_gegenbauer(n, 2, x) * np.exp(-n - 2),
    )


def errors(actual, expected, area):
    def rms(a):
        return float(np.sqrt(area @ (a**2) @ area))

    delta = actual - expected
    return dict(
        max_abs=float(np.max(np.abs(delta))),
        weighted_rms=rms(delta),
        relative_rms=rms(delta) / rms(expected),
        diagonal_mean=float(area @ actual.diagonal()),
        ideal_diagonal_mean=float(area @ expected.diagonal()),
    )


def compare(D, expected, area):
    A = square(D)
    B = 2 * square(A)
    results = {}
    for name, measured, goal in zip(("D", "A", "B"), (D, A, B), expected, strict=True):
        results[name] = dict(
            lines=[errors(u, v, area) for u, v in zip(measured, goal, strict=True)],
            summed=errors(measured.sum(axis=0), goal.sum(axis=0), area),
        )
    return results, A, B


def extend(V, area, x, A, B):
    """Propagate both endpoints after projection onto the allowed graph degrees."""
    basis = V / np.sqrt(area[:, None])
    weighted = V * np.sqrt(area[:, None])
    predictions = [np.zeros_like(x) for _ in latitude.VIEWS]
    discarded = {}
    degrees = np.repeat(np.arange(bands.SHELLS), np.arange(1, 2 * bands.SHELLS, 2))
    for kind, source, shift in (("A", A, 0), ("B", B[:-1], 1)):
        discarded[kind] = []
        for n, K in enumerate(source):
            N = n + shift
            cols = (degrees <= n) & ((n - degrees) % 2 == 0)
            U = weighted[:, cols]
            C = U.T @ K @ U
            F = basis[:, cols]
            discarded[kind].append(errors(F @ C @ F.T, K, area)["weighted_rms"])

            def panel(psi):
                return F * np.array(
                    [latitude._radial(N, int(ell), psi) for ell in degrees[cols]]
                )

            for i, (a, b) in enumerate(latitude.VIEWS):
                predictions[i] += panel(a) @ C @ panel(b).T
    views = []
    for pred, (a, b) in zip(predictions, latitude.VIEWS, strict=True):
        X = x * np.cos(a) * np.cos(b) + np.sin(a) * np.sin(b)
        target = sum(np.exp(-N - 1) * eval_chebyu(N, X) for N in range(len(A)))
        views.append(dict(angles=[a, b], **errors(pred, target, area)))
    return dict(discarded_rms=discarded, views=views)


def run():
    log, tape, receipts = receive.both("series")
    surface = bands.chart(log["faces"])
    V, w, E, G, center = prefix(log, tape, surface)
    F, pos, neg, anom = contractions(surface, V, w, E, G)
    area = surface.area / surface.area.sum()
    x = np.clip(surface.xyz @ surface.xyz.T, -1, 1)
    targets = ideal(x)
    D = dyads(F, pos)
    results, A, B = compare(D, targets, area)
    depth = extend(V, area, x, A, B)
    omitted = {}
    for key, values in (("negative", neg), ("anomalous", abs(anom))):
        omitted[key] = [float(np.max(F[:, g] ** 2 @ values[g])) for g in bands.groups()]
    unfiltered = compare(D + dyads(F, neg + anom.real), targets, area)[0]
    no_quartets = pos.copy()
    for g in bands.groups()[3:]:
        if E[g.stop - 4] - E[g.stop - 5] < 1e-6 or np.ptp(E[g][-4:]) > 1e-9:
            raise ValueError("changed split spectrum")
        no_quartets[g.stop - 4 : g.stop] = 0
    controls = compare(dyads(F, no_quartets), targets, area)[0]
    return dict(
        receipts=receipts,
        age=series.OFFSET,
        seed=series.SEED,
        pairs=int(x.size),
        radius=float(surface.radius),
        energy=E.tolist(),
        center_power=[float(center[g].sum()) for g in bands.groups()],
        quiet=quiet.quietness(G),
        positive=results,
        latitude=depth,
        omitted_max_bounds=omitted,
        full_centered_midpoint_zero=unfiltered,
        drop_two_quartets=controls,
    )


if __name__ == "__main__":
    out = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
