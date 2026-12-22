"""Forecast on sealed measurement windows, never loading the sign array."""

from functools import lru_cache
import json
import numpy as np

from ..clock_source import read as source, measure
from ..passage import read
from ..radial import project
from ..shell import depth, verify
from ..turnaround import forecast
from . import archive, orbit

RADIUS = 0.871


@lru_cache(maxsize=2)
def basis(key):
    info, _ = archive.inputs(key)
    return (
        (info["faces"], info["neighbors"]),
        project.frame(info),
        project.frame(info, check=True),
    )


def predict(info, tape, frames):
    mesh, frame, second = frames
    if mesh != (info["faces"], info["neighbors"]):
        raise ValueError("different sphere")
    rows = read.select(info, tape["lab"])
    h, se = depth.predict(info, tape, rows, frame)
    alt = verify.edge_sum(info, tape, rows, second)
    np.testing.assert_allclose(alt, h.weight, rtol=0, atol=1e-8)
    np.testing.assert_allclose(second[6], h.nu, rtol=0, atol=1e-9)
    g = float(h.gain[0])
    total = h.weight.sum(1)
    shell = (h.weight @ depth.transfer(h.nu, RADIUS))[:, 0]
    p = h.positive(np.stack([total, shell, total * g, shell * g], axis=1))
    matrix = verify.direct(info, tape, rows, second, g, [RADIUS])
    np.testing.assert_allclose(p[:, 3], matrix[:, 0], rtol=0, atol=read.PAD)
    via = orbit.tag(info, tape, rows)
    seqs = forecast.transforms(info, tape, via)
    ends, c = source.central(info, tape)
    q, occupied = source.sampled(ends, c, rows)
    avg = (tape["lo"] + tape["hi"]) / 2
    meters = [measure.meter(c, avg, occupied, b) for b in (False, True)]
    payload = []
    for i, (row, seq, path) in enumerate(zip(via, seqs, q, strict=True)):
        table, index = orbit.orbit(row, seq, tape, path)
        entry = orbit.record(table, index)
        if not abs(entry["unit"] - p[i, 0]) <= read.PAD:
            raise ArithmeticError("orbit differs from ordinary detector")
        payload.append(
            dict(
                **{k: row[k] for k in ("origin", "q", "j", "t", "ambiguous")},
                **entry,
                unit_shell=float(p[i, 1]),
                meter=float(p[i, 2]),
                shell=float(p[i, 3]),
                energy=float(path.sum()),
            )
        )
    if len({(r["j"], r["t"]) for r in payload}) != len(rows):
        raise ValueError("duplicate outcome")
    block = dict(
        n=len(rows),
        gain=g,
        se=se,
        direct_error=float(np.max(abs(p[:, 3] - matrix[:, 0]))),
        modal_error=float(np.max(abs(alt - h.weight))),
        rows=payload,
    )
    return h, block, meters


def projects():
    for level in ("L3", "L2"):
        keys = [k for k in archive.cases() if k.startswith(level)]
        frames = basis(keys[0])
        data = {}
        hands = []
        gauges = []
        for key in keys:
            hand, block, meters = predict(*archive.inputs(key), frames)
            data[key] = block
            hands.append(hand)
            gauges.append(meters)
        hand = depth.Hand(
            *(
                np.concatenate([getattr(h, n) for h in hands])
                for n in ("base", "interference", "weight", "gain")
            ),
            frames[1][6],
        )
        energy = [measure.combine([a[i] for a in gauges]) for i in (0, 1)]
        yield level, hand, dict(starts=data, cost=energy[0], centered=energy[1])


def report():
    return dict(
        plan=archive.digest(archive.HERE / "PLAN.md"),
        view=archive.digest(archive.ROOT / "hashes.json"),
        radius=RADIUS,
        panels={k: p for k, _, p in projects()},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
