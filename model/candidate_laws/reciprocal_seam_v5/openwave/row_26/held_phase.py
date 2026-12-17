"""Four terminal comparisons predict the complete material wait experiment."""

import json
from math import log
from pathlib import Path

import numpy as np

from ..row_27 import wait_operator as material
from . import untagged as src

OUT = Path(__file__).with_suffix(".json")
WORDS = (
    "35014106450324141261122562241106",
    "61266534306043363302454411465610",
    "46566020660166455424466421302115",
    "25253515506505551050156160633434",
)
N = 1 << 32
SEED = 202612171440
LOG = log(4096 / 1e-6)
HELD = OUT.parents[1] / "row_27/material_rate.json"


def encode(f):
    """Frobenius-isometric real coordinates on five-dimensional Hermitian matrices."""
    i, j = np.triu_indices(5, 1)
    z = f[..., i, j] * np.sqrt(2)
    return np.concatenate(
        [np.diagonal(f, axis1=-2, axis2=-1).real, z.real, z.imag], axis=-1
    )


def receivers():
    v = material.columns()
    frame = np.linalg.qr(v[:, [0, 1, 2, 3, 5]])[0]
    src.echo.d.close(frame @ (frame.conj().T @ v), v)
    # A single terminal vacancy pattern. No intermediate sharp test.
    turns = np.stack([src.echo.strip(tuple(map(int, w))) for w in WORDS])
    rows = turns @ frame
    tests = rows[..., None].conj() * rows[..., None, :]
    return frame, encode(tests).reshape(32, 25)


def weights(frame, design, effects):
    target = encode(frame.conj().T @ effects @ frame)
    score = target @ np.linalg.pinv(design)
    # Uniform prediction error on a trace-one preparation is at most
    # the Frobenius residual of the corresponding effect.
    residual = np.linalg.norm(score @ design - target, axis=-1)
    assert residual.max() < 1e-12
    score = score.reshape(*target.shape[:-1], 4, 8)
    terms = (np.ptp(score, axis=-1) ** 2).sum(axis=-1) / N
    return score, terms


def arms():
    for group, sign, p in src.preparations():
        if group == "unequal":
            continue
        yield group, sign, np.diag(p.flatten()).astype(complex)
        if group == "load":
            rho = np.diag(p.flatten()).astype(complex)
            rho[3, 5] = sign * 1j * 7 / 64
            rho[5, 3] = rho[3, 5].conjugate()
            yield "phase", sign, rho


def forecast(counts, score):
    return np.einsum("...ij,ij->...", score, counts / N)


def width(terms):
    return np.sqrt(terms * LOG / 2)


def stored(x):
    return np.rint(x * 10**10).astype(np.int64).tolist()


def report():
    held = json.loads(HELD.read_bytes())
    old = json.loads(src.OUT.read_bytes())
    for key in ("manifest", "extract"):
        assert held[key] == old[key]
    v = material.columns()
    frame, design = receivers()
    curves = material.effects()
    score, terms = weights(frame, design, curves)
    assert score.shape == (2, 23, 4, 8)
    rng = np.random.default_rng(SEED)
    forecasts = {}
    banks = []
    for group, sign, source in arms():
        # The linear forecast receives the four terminal histograms.
        assert np.linalg.eigvalsh(source)[0] > -1e-12
        rho = v @ source @ v.conj().T
        probs = (design @ encode(frame.conj().T @ rho @ frame)).reshape(4, 8)
        counts = np.array([rng.multinomial(N, np.maximum(0, p)) for p in probs])
        predicted = forecast(counts, score)
        exact = np.trace(curves @ rho, axis1=-2, axis2=-1).real
        forecasts[group, sign] = predicted
        exposed = {}
        for i, name in enumerate(("H", "Y")):
            if group == "phase":
                p = exact[i]
                hits = rng.multinomial(N, np.r_[1 - p[0], -np.diff(p), p[-1]])
                m = N
                survivors = m - np.cumsum(hits[:-1])
            else:
                rec = next(
                    b
                    for b in held["banks"]
                    if b["observer"] == name and b["change"] == group
                )
                m = held["completed_per_sign"]
                key = "plus_survivors" if sign == 1 else "minus_survivors"
                survivors = np.array(rec[key][1:])
            err = abs(predicted[i] - survivors / m)
            assert np.all(err < width(terms[i] + 1 / m) + 1e-12)
            assert np.all(abs(predicted[i] - exact[i]) < width(terms[i]) + 1e-12)
            exposed[name] = {
                "predicted": stored(predicted[i]),
                "starts": m,
                "observed": survivors.tolist(),
                "largest_error": stored(err.max()),
                "largest_bound": stored(width(terms[i] + 1 / m).max()),
            }
        banks.append(
            {"mode": group, "sign": sign, "counts": counts.tolist(), "wait": exposed}
        )
    gaps = {
        name: stored(forecasts[name, 1][:, 18] - forecasts[name, -1][:, 19])
        for name in ("load", "transfer", "phase")
    }
    return {
        "manifest": held["manifest"],
        "extract": held["extract"],
        "seed": SEED,
        "orders": WORDS,
        "per_setting": N,
        "units": 10**10,
        "smallest": stored(np.linalg.svd(design, compute_uv=False)[-1]),
        "banks": banks,
        "contrast_19": gaps,
        "contrast_19_bound": stored(width(terms[:, 18] + terms[:, 19])),
        "survival_bound": stored(width(terms)),
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
