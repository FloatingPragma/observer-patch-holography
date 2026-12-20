"""Does the compact triplet determinant supply a conserved integer?"""

from collections import Counter
import json
import numpy as np
from ...unison_loom import reader
from ...unison_reply import front, packet
from . import heat, random_runs, validation_runs, runs, scalar


def sector(raw):
    raw = np.array(raw)
    np.testing.assert_allclose(raw.sum(1), 0, atol=1e-10, rtol=0)
    small = np.angle(np.exp(1j * raw))
    total = small.sum(1) / (2 * np.pi)
    np.testing.assert_allclose(total, total.round(), atol=1e-10, rtol=0)
    return dict(
        flux=total.round().astype(int).tolist(), margin=float(np.pi - abs(small).max())
    )


def random(panel):
    rows = []
    errors = []
    check = 0.0
    for name, (i, t, h) in panel.load():
        if not len(h):
            rows.append(dict(key=name, flux=[]))
            continue
        mesh = reader.layout(i)
        d, b, orient = scalar.layout(i)
        z = (t["lo"][0] - t["hi"][0]) / (2 * np.sqrt(3))
        u = heat.decode(mesh, z)
        electric = np.zeros_like(u)
        raw = []
        for j, gain in enumerate(front._gains(mesh, front._words(i), t["lab"])):
            raw.append(z @ b)
            traces, force = reader.loops_and_gradient(mesh, u)
            electric += gain[:, None, None] * reader.Y - reader.H * force
            centre = electric[:, :3, :3].trace(axis1=1, axis2=2).imag
            # Forecast these meters before reading them. The next step uses no meter error.
            errors.append(
                np.r_[(t["rate"][j] - traces).ravel(), t["close"][j] - centre]
            )
            z = z + centre / 3
            u = u @ reader.drift(electric)
            check = max(
                check, float(abs(np.linalg.det(u[:, :3, :3]) - np.exp(1j * z)).max())
            )
        rows.append(dict(key=name, **sector(raw)))
    return dict(
        meter_count=int(np.size(errors)),
        error_mean=float(np.mean(errors)),
        error_rms=float(np.sqrt(np.mean(np.square(errors)))),
        determinant_error=check,
        **summary(rows),
    )


def summary(rows):
    a = [r for r in rows if r["flux"]]
    counts = Counter(r["flux"][0] for r in a)
    moves = [int(np.count_nonzero(np.diff(r["flux"]))) for r in a]
    return dict(
        arms=len(rows),
        opening={str(k): v for k, v in sorted(counts.items())},
        followed=sum(len(r["flux"]) > 1 for r in a),
        changed=sum(v > 0 for v in moves),
        changes=sum(moves),
        intervals=sum(len(r["flux"]) - 1 for r in a),
        margin=min(r["margin"] for r in a),
        rows=rows,
    )


def paths():
    held = {}
    for (name, n, k, s), (key, (i, t, h)) in zip(
        runs.cases(), runs.load(), strict=True
    ):
        if key != name:
            raise ValueError("wrong arm")
        if not n:
            held[k, s] = t
    _, b, ori = scalar.layout(i)
    rows = []
    for k in range(len(runs.PATHS)):
        p, m = held[k, 1], held[k, -1]
        e = (p["close"][:25] - m["close"][:25]) / 2
        raw = np.r_[np.zeros((1, 12)), np.cumsum(e[:-1] @ b / 3, axis=0)]
        y = (p["rate"][:25] - m["rate"][:25]) / 2
        np.testing.assert_allclose(
            3 * np.sin(raw / 3), y[:, :, 1] * ori, atol=1e-10, rtol=0
        )
        np.testing.assert_allclose(
            -2 * np.sin(raw / 2), y[:, :, 3] * ori, atol=1e-10, rtol=0
        )
        rows.append(dict(key=str(k), peak=float(abs(raw).max()), **sector(raw)))
    return summary(rows)


def report():
    return dict(
        receipts=[packet.digest(p.BOOK) for p in (random_runs, validation_runs, runs)],
        first=random(random_runs),
        repeat=random(validation_runs),
        paths=paths(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
