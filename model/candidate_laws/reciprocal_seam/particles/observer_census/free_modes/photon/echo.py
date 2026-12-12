"""A charged write and one-step return on the catalogued 27-face aperture."""

import json
import sys
from pathlib import Path

import numpy as np
import sympy as sy
from scipy.stats import beta

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parents[6]), str(HERE.parent)]
from modes import field, launch, material, witness, need
from model.candidate_laws.reciprocal_seam.electric import repair_terms, VACANT, DOUBLE

H, ACTION, T, W = 1 / 3, 18, 26, 2.25
SEED = 30004791520251


def apparatus():
    run, chart, _ = field.load(field.MOUNT)
    edges, faces, opening, c = field.incidence(chart)
    sources = material(field.MOUNT, run, edges, opening)
    shots = witness(run["seed"], sources)
    banned = {x for s in sources for x in s["owners"]}
    candidates = [j for j, e in enumerate(edges) if not banned.intersection(e)]
    pivots = sy.Matrix(c[candidates].tolist()).T.rref()[1]
    rows = [candidates[i] for i in pivots]
    need(len(rows) == 27 and len(sources) == 6, "Remote electric basis")

    def shot(number):
        word = next(key for key, value in shots.items() if value == number)
        J = np.zeros_like(opening)
        for source, value in zip(sources, word, strict=True):
            J[source["edge"]] = value
        return J

    J = shot(40)
    need(not shot(17).any() and np.array_equal(shot(0), opening), "Opening")
    need(
        np.flatnonzero(J).tolist() == [71]
        and J[71] == -3
        and tuple(edges[71]) == (1597173417, 1597173422),
        "Contact",
    )
    terms = repair_terms(VACANT, DOUBLE)
    need(
        len(terms) == 4
        and all(
            {(t.flux, 2 * t.amplitude) for t in terms if t.collar[0] == i}
            == {(0, 1), (-3, -1)}
            for i in (0, 1)
        ),
        "Strict amplitudes",
    )
    digest, bank = launch(
        field.COLLIDER,
        edges,
        faces,
        opening,
        {"isolated": J - opening, "blank": -opening},
        T,
    )
    # Returning the charge after one comparison subtracts a delayed copy.
    pulse = bank["isolated"]
    echo = field.increments(pulse)
    need(not bank["blank"].any(), "Blank")
    old = field.listeners(chart, edges, c)[0]
    need([int(np.flatnonzero(echo[:, i])[0]) + 1 for i in old] == [2, 3], "Arrivals")
    return (
        edges,
        rows,
        c.astype(float),
        J.astype(float),
        opening.astype(float),
        digest,
        echo,
    )


def source(c, J, opening, echo, rows):
    k, V = np.linalg.eigh(c.T @ c)
    F = c @ V
    nu = np.sqrt(k - H * H * k * k / 4)
    theta = 2 * np.arcsin(H * np.sqrt(k) / 2)

    def mode(j):
        a = (F.T @ j) / k
        return (nu - 0.5j * H * k) * a / np.sqrt(2 * ACTION * nu)

    z = mode(J)

    def norm(x):
        return float(np.vdot(x, x).real)

    d = z * (np.exp(-1j * theta) - 1)
    # Independent variance of the pre-write vacuum link predicts overlap.
    M = H**2 * np.sum((F.T @ J) ** 2 / nu) / (2 * ACTION)
    need(abs(norm(d) - M) < 1e-13, "Echo norm")
    for t in range(1, T + 1):
        D = d * np.exp(-1j * (t - 1) * theta)
        mean = F @ (np.sqrt(2 * ACTION / nu) * D.real)
        need(
            np.max(np.abs(mean - echo[t - 1].astype(float) / 9**t)) < 1e-12,
            "Seam replay",
        )
    # Unit variance receiver from electric readings only.
    l = np.linalg.svd(np.stack([D.real, D.imag]), full_matrices=False)[2][0]
    if l @ D.real < 0:
        l = -l
    coeff = np.linalg.solve(F[rows].T, l * np.sqrt(2 * nu / ACTION))
    projection = (coeff @ F[rows]) * np.sqrt(ACTION / (2 * nu))
    need(abs(norm(projection) - 1) < 1e-12, "Vacuum gain")
    a, b = (projection @ D).real, (projection @ D).imag
    need(abs(coeff @ mean[rows] - 2 * a) < 1e-12, "Output shift")
    values = {}
    for name, n in [("shot40", norm(z)), ("shot0", norm(mode(opening)))]:
        values[name] = dict(mean=n, one=n * np.exp(-n), vacuum=np.exp(-n))
    return M, a, b, coeff, values


def selected(M, phase=0):
    p = (1 - np.exp(-M / 2) * np.cos(phase)) / 2
    return dict(
        dark=p,
        one=M * np.exp(-M) / (4 * p),
        factorial_lower=M * (1 - M) / (4 * p),
        two_or_more_upper=M * M / (8 * p),
    )


def bank(M, a, b, seed=SEED, w=W):
    rng = np.random.default_rng(seed)
    # Mixture proposal equals the marginal when the source sign is ignored.
    sizes = np.zeros(4, dtype=int)
    sums = np.zeros(4)
    for _ in range(128):
        u = rng.normal(size=65536) + rng.choice([-a, a], size=65536)
        fringe = np.exp(-(M - a * a - b * b) / 2) * np.cos(b * u) / np.cosh(a * u)
        need(np.max(abs(fringe)) <= 1, "Sign probability")
        sign = rng.random(u.size) < (1 - fringe) / 2
        marked = rng.random(u.size) < 0.5
        y = np.cos(w * u)
        for j, mask in enumerate([sign, ~sign, marked, slice(None)]):
            sizes[j] += y[mask].size
            sums[j] += y[mask].sum()
    total = int(sizes[-1])
    n = int(sizes[0])
    lo, hi = beta.ppf(0.001, n, total - n + 1), beta.ppf(0.999, n + 1, total - n)
    need(lo < selected(M)["dark"] < hi, "Source rate")
    bound = np.exp(-w * w / 2)
    v = np.exp(-M / 2)
    base = bound * np.cos(w * a)
    cross = bound * v * np.cosh(w * b)
    theory = np.array([(base - cross) / (1 - v), (base + cross) / (1 + v), base, base])
    radii = np.sqrt(2 * np.log(1000) / sizes)
    means = sums / sizes
    need(np.all(abs(means - theory) < radii), "Quadrature check")
    need(
        means[0] + radii[0] < -bound and np.all(abs(means[1:]) - radii[1:] < bound),
        "Controls",
    )
    upper = -2 * np.log1p(-2 * hi)
    need(hi < 0.5, "Positive visibility")
    return dict(
        seed=seed,
        dark_interval=[lo, hi],
        M_upper=upper,
        coherent_limit=bound,
        groups={
            key: dict(
                n=int(sizes[i]), mean=means[i], radius=radii[i], prediction=theory[i]
            )
            for i, key in enumerate(["dark", "bright", "marked", "ignored"])
        },
    )


def main():
    edges, rows, c, J, opening, digest, echo = apparatus()
    M, a, b, coeff, sharp = source(c, J, opening, echo, rows)
    phase = H * (J @ J) / (2 * ACTION)
    trials = bank(M, a, b)
    upper = trials["M_upper"]
    need(upper < 0.1, "Small displacement interval")
    trials.update(
        single_lower=selected(upper)["one"],
        factorial_lower=selected(upper)["factorial_lower"],
    )
    result = dict(
        run=field.RUN,
        release=field.RELEASE,
        manifest_sha256=field.MANIFEST,
        engine_sha256=digest,
        sharp=sharp,
        echo_norm_squared=M,
        corrected=selected(M),
        uncorrected_zero_background=selected(M, phase),
        marked_one=M * np.exp(-M) / 2,
        comparison=T,
        cosine_frequency=W,
        real=a,
        imag=b,
        receiver=[[edges[i], w] for i, w in zip(rows, coeff)],
        trials=trials,
    )
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
