"""Matched opposite apertures on the eleven-home registration."""

import json
from math import log, log1p
from pathlib import Path

import numpy as np

from . import eleven_faces as faces

OUT = Path(__file__).with_suffix(".json")
PILOT = OUT.parents[1] / "row_26" / "seven_echo.json"
Z = (0.5, 0.75)
EPS = 1e-5  # sensitivity study, per signed input
PANELS = {"E": "FHD", "A": "JGB"}


def lengths(panel, home, data):
    """Three static distances. Infer the missing branch by the off-tree star."""
    source = json.loads(PILOT.read_text())["source"]
    assert data["runs"][source["run"]] == source["manifest_sha256"]
    assert source["guide"] == [data["homes"][h] for h in "GABCDEH"]
    x = np.rint(18 * np.asarray(source[panel]["pilot"]) / source["den"])
    ref = np.diff(x, axis=0)[[1, 2, 4]]
    w = np.diag(0.5 / np.max(abs(ref), axis=0))
    i, j, k = (5, 6, 4) if home == "E" else (1, 0, 2)
    middle, far = x[j] - x[i], x[k] - x[i]
    legs = np.array([-middle - far, middle, far])
    projected = w @ ref.T @ np.linalg.solve(ref @ w @ ref.T, ref @ w)
    return {
        key: np.sqrt(np.diag(legs @ metric @ legs.T))
        for key, metric in (("projected", projected), ("full", w))
    }


def opposite(data, x, y):
    a, b = [set(data["faces"][h]) for h in (x, y)]
    (i,), (j,) = a - b, b - a
    teams = [{h for h, _ in data["apertures"][k]} for k in (i, j)]
    assert data["homes"][x] in teams[0] and data["homes"][y] in teams[1]
    assert teams[0].isdisjoint(teams[1])
    return i, j


def score(pair, matrices, eps=EPS):
    i, j = pair
    terms = []
    error = 0
    for z, f in zip(Z, matrices, strict=True):
        rem = z**210 * (211 - 210 * z) / (1 - z) ** 2
        bound = eps / (1 - z) + rem
        total = 0
        for k, col, sign in ((i, j, 1), (j, i, 1), (i, i, -1), (j, j, -1)):
            if f[k, col] <= bound:
                raise ValueError("positive transfer not resolved")
            total += sign * log(f[k, col])
            error -= log1p(-bound / f[k, col])
        terms.append(total)
    factor = 2 * log(Z[1] / Z[0])
    return (terms[1] - terms[0]) / factor, error / factor


def panel(home, data, matrices):
    targets = PANELS[home]
    pairs = [opposite(data, home, y) for y in targets]
    values = [score(ij, matrices) for ij in pairs]
    near, middle, far = (v for v, _ in values)
    en, em, ef = (e for _, e in values)
    predictions = {}
    for name, d in lengths("P", home, data).items():
        q = (d[1] - d[0]) / (d[2] - d[0])
        held = near + q * (far - near)
        predictions[name] = dict(
            ratio=q,
            held=held,
            residual=middle - held,
            error_bound=em + (1 - q) * en + q * ef,
        )
    if abs(far - near) <= ef + en:
        raise ValueError("endpoint contrast not resolved")
    ratios = [
        (middle - near + x * (em + en)) / (far - near + y * (ef + en))
        for x in (-1, 1)
        for y in (-1, 1)
    ]
    return dict(
        targets=targets,
        pairs=pairs,
        scores_and_error=values,
        predictions=predictions,
        ratio=(middle - near) / (far - near),
        ratio_bounds=[min(ratios), max(ratios)],
    )


def report():
    data = json.loads(faces.OUT.read_text())
    matrices = [faces.transform(z) for z in Z]
    return dict(
        lag_sha256=data["both_signals_sha256"],
        pilot_extract_sha256=faces.digest(PILOT),
        assumed_input_error=EPS,
        weights=Z,
        panels={h: panel(h, data, matrices) for h in PANELS},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
