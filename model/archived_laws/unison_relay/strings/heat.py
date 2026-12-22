"""First two angular reports. Use comparisons, imported contact words and opening contrasts."""

import json
import numpy as np
from scipy.stats import binom
from ...chime import ports
from ...unison_loom import balance, reader
from ...unison_reply import front, packet
from ..exchange import bearing_runs
from . import random_runs as runs


def estimate(values):
    a = np.asarray(values)
    return dict(
        n=len(a), mean=float(a.mean()), se=float(a.std(ddof=1) / np.sqrt(len(a)))
    )


def compare(y, x, other):
    return float(np.sum((y - other) ** 2 - (y - x) ** 2) / 6)


def decode(m, z):
    return reader.pulses(ports.H[m.port], z)


def operator():
    # Numerical calibration from older signed trace comparisons, not a fit to random starts.
    book = json.loads((bearing_runs.HERE / "chart.json").read_bytes())
    if book["receipt"] != packet.digest(bearing_runs.BOOK):
        raise ValueError("angular calibration")
    lap = np.array(book["matrix"])
    if np.max(abs(lap - lap.round())) > 1e-8:
        raise ValueError("off integral diagram")
    return lap.round().astype(int)


def report(panel=runs):
    sign_scores = {k: [] for k in ("full", "sine", "unremoved", "gain", "zero")}
    lap = operator()
    left, right = np.where(np.triu(abs(lap) == 1, 1))
    orient = np.sign(np.linalg.eigh(lap)[1][:, 0])
    if len(left) != 30 or np.any(lap @ orient):
        raise ValueError("not spherical")
    moments = {
        k: []
        for k in (
            "one",
            "two",
            "pentagon",
            "joined",
            "opposed",
            "next_link",
            "next_increment",
            "next_pentagon",
            "next_joined",
        )
    }
    gains = {
        k: []
        for k in (
            "opening_vs_identity",
            "next_vs_fresh",
            "next_vs_frozen",
            "next_vs_no_gain",
            "next_vs_no_loop",
        )
    }
    matrix = []
    steps = []
    err = 0.0
    for _, (i, t, h) in panel.load():
        steps.append(len(h))
        if not len(h):
            continue
        mesh = reader.layout(i)
        c = balance.loops(i, balance.design(i)[0])
        np.testing.assert_array_equal(c.T @ c, lap)
        z = (t["lo"] - t["hi"]) / (2 * np.sqrt(3))
        ring = (z[0] @ c) * orient
        matrix.append(np.outer(z[0] @ c, z[0] @ c))
        for k, v in [
            ("one", z[0]),
            ("two", 2 * z[0]),
            ("pentagon", ring),
            ("joined", ring[left] + ring[right]),
            ("opposed", ring[left] - ring[right]),
        ]:
            moments[k].append(np.cos(v).mean())
        u = decode(mesh, z[0])
        err = max(
            err, float(np.max(abs(np.linalg.det(u[:, :3, :3]) - np.exp(1j * z[0]))))
        )
        initial, grad = reader.loops_and_gradient(mesh, u)
        gains["opening_vs_identity"].append(
            compare(t["rate"][0], initial, np.array([3, 0, 2, 0]))
        )
        if len(h) < 2:
            continue
        gain = front._gains(mesh, front._words(i)[:1], t["lab"][:1])[0]
        kick = gain[:, None, None] * reader.Y
        field = -reader.H * grad

        def traces(impulse):
            return reader.loops_and_gradient(mesh, u @ reader.drift(impulse))[0]

        next_mean = traces(kick + field)
        alternatives = dict(
            fresh=reader.loops_and_gradient(mesh, decode(mesh, z[1]))[0],
            frozen=initial,
            no_gain=traces(field),
            no_loop=traces(kick),
        )
        for label, other in alternatives.items():
            gains["next_vs_" + label].append(compare(t["rate"][1], next_mean, other))
        # Second-link determinant from the first noisy close, without evaluating the kick.
        # At these reads the second active write is decided by load consent alone.
        phase = t["close"][0] / 3
        force = field[:, :3, :3].trace(axis1=1, axis2=2).imag
        simple = -c @ np.sin(z[0] @ c)
        residual = np.sin(phase - gain / 3)
        for k, v in (
            ("full", force @ residual),
            ("sine", simple @ residual),
            ("unremoved", force @ np.sin(phase)),
            ("gain", gain @ np.sin(phase - force / 3)),
            ("zero", np.zeros_like(force) @ residual),
        ):
            sign_scores[k].append(float(v))
        new = (z[0] + phase) @ c * orient
        for k, v, length in [
            ("next_link", z[0] + phase, 1),
            ("next_increment", phase, 1),
            ("next_pentagon", new, 5),
            ("next_joined", new[left] + new[right], 8),
        ]:
            moments[k].append(np.cos(v).mean() * np.exp(length / 6))
    cov = np.mean(matrix, axis=0)
    return dict(
        receipt=packet.digest(panel.BOOK),
        chart=packet.digest(bearing_runs.HERE / "chart.json"),
        total=len(steps),
        seals=len(steps) * 20,
        writes=sum(steps),
        empty=steps.count(0),
        determinant_error=err,
        moments={k: estimate(x) for k, x in moments.items()},
        opening_prediction={
            k: float(np.exp(-length / 2))
            for k, length in zip(
                ("one", "two", "pentagon", "joined", "opposed"),
                (1, 4, 5, 8, 12),
                strict=True,
            )
        },
        angular=dict(
            diagonal=float(np.trace(cov) / 12),
            adjacent=float((cov[left, right] * orient[left] * orient[right]).mean()),
            frobenius_error=float(np.linalg.norm(cov - lap)),
            cov=cov.tolist(),
        ),
        signed={k: sign_test(x) for k, x in sign_scores.items()},
        likelihood={
            k: dict(**estimate(x), sum=float(sum(x))) for k, x in gains.items()
        },
    )


def sign_test(x):
    positive = sum(v > 0 for v in x)
    n = sum(v != 0 for v in x)
    return dict(
        used=n, positive=positive, tail=float(binom.sf(positive - 1, n, 0.5)), scores=x
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
