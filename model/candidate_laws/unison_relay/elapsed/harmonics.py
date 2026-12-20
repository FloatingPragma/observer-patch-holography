"""Sign prediction by translation of two integer harmonics on recorded links."""

import json
from math import log
import numpy as np
from ...chime import ports
from ...unison_loom import reader
from ...unison_reply import front, packet
from . import ordinary, runs, circle_runs

GAPS = (5, 0, -5, 4, 6)


def predict(mesh, words, tape):
    """Forecast current first reads from a prefix with no signs or detector inputs."""
    if (
        not 1 <= len(words) <= 2
        or set(tape) != {"lab", "lo", "hi"}
        or any(len(a) != len(words) for a in tape.values())
    ):
        raise ValueError("invalid prefix")
    masks = runs.readmask(words)
    gains = front._gains(mesh, words, tape["lab"])
    angles = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    z = angles[0].copy()
    index = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    base = np.tile(reader.RESET, (mesh.n, 1))
    phase = np.zeros(mesh.n)
    live = np.ones(mesh.n, dtype=bool)
    crossed = np.zeros(mesh.n, int)
    for k, lab in enumerate(tape["lab"]):
        base = base @ ordinary.step(1).T
        turn = reader.pulses(ports.H[mesh.port], angles[k])
        if k == 0:
            link = turn
        su = link.copy()
        su[:, :3, :3] *= np.exp(-1j * z / 3)[:, None, None]
        su[:, 3:, 3:] *= np.exp(1j * z / 2)[:, None, None]
        for block in (su[:, :3, :3], su[:, 3:, 3:]):
            if np.max(np.abs(np.linalg.det(block) - 1)) > 1e-11:
                raise ValueError("determinant drift")
        for a, b in front._contacts(lab):
            i, j = min(a, b), max(a, b)
            e = index[i, j]
            left = turn[e] @ base[i]
            right = turn[e].conj().T @ base[j]
            if gains[k, e]:
                left, right = su[e].conj().T @ right, su[e] @ left
                phase[i], phase[j] = phase[j] - z[e] / 6, phase[i] + z[e] / 6
                live[i], live[j] = live[j], live[i]
                crossed[i], crossed[j] = crossed[j] + 1, crossed[i] + 1
            base[i], base[j] = left, right
        if k + 1 < len(words):
            live[masks[k]] = False
            grad = reader.loops_and_gradient(mesh, link)[1]
            impulse = gains[k, :, None, None] * reader.Y - reader.H * grad
            z += np.trace(impulse[:, :3, :3], axis1=1, axis2=2).imag / 3
            link = link @ reader.drift(impulse)

    result = {}
    for end in np.flatnonzero(live & masks[-1]):
        a = base[end, 0]
        b = base[end, 3] * (-1j if end % 2 else 1)
        angle = phase[end]

        def chance(m, n):
            return float(
                abs(a * np.exp(1j * m * angle) + b * np.exp(1j * n * angle)) ** 2 / 2
            )

        p = {str(g): chance(g - 3, -3) for g in GAPS}
        if abs(p["5"] - chance(9, 4)) > 1e-12:
            raise ValueError("common shift")
        result[int(end)] = dict(p=p, alpha=float(angle), crossings=int(crossed[end]))
    return result


def readings(i, t, h):
    mesh = reader.layout(i)
    w = front._words(i)
    for length in range(1, min(len(w), 2) + 1):
        tape = {name: t[name][:length] for name in ("lab", "lo", "hi")}
        records = predict(mesh, w[:length], tape)
        reference = ordinary.predict(mesh, w[:length], tape)
        if records.keys() != reference.keys():
            raise ValueError("first reads")
        for end, row in records.items():
            err = abs(row["p"]["5"] - reference[end]["p"]["nominal"])
            if err > 1e-11:
                raise ValueError("link representation")
            sign = int(h[length - 1, end])
            if abs(sign) != 1:
                raise ValueError("detector")
            yield dict(home=end, write=length, sign=sign, error=err, **row)


def score(rows, gap):
    value = expected = 0.0
    for row in rows:
        p, q = row["p"]["5"], row["p"][str(gap)]
        if not 0 < p < 1 or not 0 < q < 1:
            raise ValueError("boundary")
        a, b = log(p / q), log((1 - p) / (1 - q))
        value += a if row["sign"] > 0 else b
        expected += p * a + (1 - p) * b
    return dict(observed=value, predictable=expected, passes=value >= log(400))


def report():
    cases = {
        key: dict(writes=len(h), readings=list(readings(i, t, h)))
        for key, (i, t, h) in circle_runs.load()
    }
    all_rows = [r for v in cases.values() for r in v["readings"]]
    return dict(
        receipt=packet.digest(circle_runs.BOOK),
        starts=len(cases),
        writes=sum(v["writes"] for v in cases.values()),
        stops=[sum(v["writes"] == k for v in cases.values()) for k in range(2)],
        first=sum(r["write"] == 1 for r in all_rows),
        total=len(all_rows),
        worst_error=max(r["error"] for r in all_rows),
        cutoff=log(400),
        gaps={str(g): score(all_rows, g) for g in GAPS[1:]},
        cases=cases,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
