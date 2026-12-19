"""Recheck all station classifications by integrating the metric in a second basis."""

import json
import numpy as np
from scipy.linalg import svd
from scipy.special import gammainccinv

from ...unison_loom import moment_map, relativity as kg
from ..dipole_clock import wall
from . import drive, station, waves


def layout(info):
    C, _ = kg.oriented(info)
    weights = np.sqrt(abs(C).sum(0) / 6)
    U, k, V = svd(C / weights, full_matrices=False)
    ids = np.argsort(k)[1:9]
    k = k[ids]
    V = V[ids, :].T
    basis = station.harmonics(kg.chart(info["faces"]).xyz)
    A = np.zeros((8, 8))
    for d in (1, 2):
        cut = kg.band(d)
        left, _, right = svd((basis[:, cut] * weights[:, None]).T @ V[:, cut])
        A[cut, cut] = left @ right
    # Electric edge projection in the common real angular basis.
    P = U[:, ids] @ A.T
    model = wall.calibrate([k[:3].mean(), k[3:].mean()])
    q = np.repeat(model["roots"][:2], (3, 5))
    v = model["speed"]
    B = k * np.sqrt(v * q / np.sin(v * q))
    return P, B, v


def forms(p, centres):
    out = []
    worst = 0.0
    for n in [*centres, np.zeros(3)]:
        R = station.RADIUS if np.any(n) else 1.0
        A = waves.metric_volume(n, R, p, 12)
        worst = max(worst, np.max(np.abs(A[:8, 8:])))
        out.append([A[:8, :8], A[8:, 8:]])
    return np.array(out).transpose(1, 0, 2, 3), worst


def interval(form, observation, scale, radius):
    # Project directly onto positive and negative eigenspaces.
    eigen, vectors = np.linalg.eigh(form * scale[:, None] * scale[None, :])
    x = np.einsum("sjk,tj->skt", vectors, observation, optimize=True) ** 2
    answer = np.zeros((2, len(form), len(observation)))
    for sign in (1, -1):
        a = np.clip(sign * eigen, 0, None)
        z = np.sqrt((a[:, :, None] * x).sum(axis=1))
        width = np.sqrt(a.max(axis=1))[:, None] * radius
        lo, hi = np.maximum(0, z - width) ** 2, (z + width) ** 2
        answer += np.stack([lo, hi] if sign == 1 else [-hi, -lo])
    return answer


def recheck(squares, P, B, v, tape):
    X = (tape["lo"][0] - tape["hi"][0]) @ P / (2 * np.sqrt(3))
    y = (tape["close"][:-1] @ P) / 2 + (tape["lo"][1:] @ P + tape["hi"][1:] @ P) / 4
    integrated = np.vstack([3 * X, 3 * X + np.cumsum(y[:-1], axis=0)]) + y / 2
    radius = np.sqrt(3 * gammainccinv(4, 0.005 / station.COUNT))
    a = interval(squares[0], y, 1 / B, radius)
    b = interval(
        squares[1], integrated, B / (9 * v), radius * np.sqrt(np.arange(len(y)) + 0.25)
    )
    lower, upper = a + b

    # A later maximum minus this upper limit (and the reverse).
    def best(low, high):
        return np.max(
            np.maximum.accumulate(low[:, :0:-1], axis=1)[:, ::-1] - high[:, :-1], axis=1
        )

    return dict(rise=best(lower, upper), fall=best(-upper, -lower))


def run():
    report = json.loads((drive.HERE / "stations.json").read_bytes())
    p = np.array(
        json.loads((drive.HERE / "results.json").read_bytes())["scales"]["modes"]
    )
    largest = 0.0
    first = True
    out = {}
    for _, key, info, tape in drive.receipts():
        if first:
            geometry = {k: info[k] for k in ("faces", "neighbors", "level")}
            M, cross = forms(p, moment_map.bearings(info))
            first = False
        if any(info[k] != y for k, y in geometry.items()):
            raise ValueError("incompatible charts")
        P, B, v = layout(info)
        row = recheck(M, P, B, v, tape)
        for kind, scores in row.items():
            test = report["cases"][key][kind]
            bits = np.unpackbits(
                np.frombuffer(bytes.fromhex(test["resolved"]), np.uint8)
            )
            np.testing.assert_array_equal(scores[:-1] > 0, bits.astype(bool))
            for j, name in [(0, "home0"), (319, "home319"), (320, "whole")]:
                value = test[name][2]
                if (value > 0) != (scores[j] > 0):
                    raise ArithmeticError("sign reversal")
                largest = max(largest, abs(value - scores[j]))
        out[key] = dict(
            rise=int(np.sum(row["rise"][:-1] > 0)),
            fall=int(np.sum(row["fall"][:-1] > 0)),
            closest=float(min(np.min(abs(y)) for y in row.values())),
        )
        print(key, out[key], flush=True)
    return dict(largest_example_error=largest, velocity_cross=cross, cases=out)


if __name__ == "__main__":
    result = run()
    (drive.HERE / "independent.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
