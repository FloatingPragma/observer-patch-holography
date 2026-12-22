"""Read every signed transfer from the Latch offers and closes alone."""

import json
from pathlib import Path
import numpy as np

from ....chime import ports
from ....unison_loom import reader
from ....unison_reply import front, packet
from ..refinement import read
from . import fresh, reservoir, seats

OUT = Path(__file__).with_suffix(".json")
OPTIONS = np.array([-1, 0, 1])
TOL = 1e-7


def layout(info):
    return reader.layout({k: info[k] for k in ("level", "faces", "partners")})


def central(e):
    return e[:, :3, :3].trace(axis1=1, axis2=2).imag


def hypotheses(m, avg, d, force):
    """Rows are contacts. Columns are −1, 0, +1 at the lower address."""
    if np.any(d == 0):
        raise ValueError("tied offer")
    x = avg - m
    r2 = x * x + d * d
    f = OPTIONS[None, :]
    reserve = 1 + 2 * abs(m[:, None]) - f * f - 2 * m[:, None] * f
    return (
        (m - force / 3)[:, None] + f + x[:, None] * np.sqrt(1 + reserve / r2[:, None])
    )


def recover(mesh, lo, hi, close, tol=TOL):
    """Prefix reader. Reject uncalibrated inputs or an ambiguous read."""
    if not (lo.shape == hi.shape == close.shape and lo.shape[1] == len(mesh.pair)):
        raise ValueError("columns")
    gains, scores = [], []
    avg, d = (lo + hi) / 2, (lo - hi) / 2
    r2 = avg[0] ** 2 + d[0] ** 2
    if np.any(r2 == 0):
        raise ValueError("degenerate start")
    angle = d[0] * np.sqrt((1 + 1 / r2) / 3)
    u = reader.pulses(ports.H[mesh.port], angle)
    e = np.zeros_like(u)
    for a, z, c in zip(avg, d, close, strict=True):
        _, grad = reader.loops_and_gradient(mesh, u)
        predicted = hypotheses(central(e), a, z, central(grad))
        error = abs(predicted - c[:, None])
        if not np.all(np.sum(error <= tol, axis=1) == 1):
            raise ValueError("ambiguous or missing gain")
        gain = OPTIONS[error.argmin(axis=1)]
        scores.append(error)
        gains.append(gain)
        e += gain[:, None, None] * reader.Y - grad / 3
        u = u @ reader.drift(e)
    return np.stack(gains), np.stack(scores)


def grade(info, tape, inferred, errors):
    words = read.words(info)
    mesh = layout(info)
    gains = front._gains(mesh, words, tape["lab"])
    np.testing.assert_array_equal(gains, inferred)
    sorted_errors = np.sort(errors, axis=-1)
    active = gains != 0
    return dict(
        writes=len(gains),
        contacts=gains.size,
        first_active=int(active[0].sum()),
        active=int(active.sum()),
        zero_misses=int((errors[:, :, 1] > TOL).sum()),
        max_error=float(sorted_errors[:, :, 0].max()),
        nearest_alternative=float(sorted_errors[:, :, 1].min()),
        local_61=inferred[:, 61].tolist(),
    )


def inputs():
    for dataset in (fresh, seats, reservoir):
        for arm, (info, t, _) in dataset.load():
            yield dataset.__name__.split(".")[-1], fresh.name(arm), info, t


def report():
    cases = {}
    for group, key, info, t in inputs():
        pred, errors = recover(layout(info), t["lo"], t["hi"], t["close"])
        cases.setdefault(group, {})[key] = grade(info, t, pred, errors)
    return dict(
        receipts=[
            packet.digest(p)
            for p in (fresh.paths("fresh")[0], seats.BOOK, reservoir.BOOK)
        ],
        tolerance=TOL,
        cases=cases,
    )


if __name__ == "__main__":
    data = report()
    for group, cases in data["cases"].items():
        print(
            group,
            {
                k: sum(r[k] for r in cases.values())
                for k in ("writes", "contacts", "active", "first_active", "zero_misses")
            },
            max(r["max_error"] for r in cases.values()),
            min(r["nearest_alternative"] for r in cases.values()),
        )
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
