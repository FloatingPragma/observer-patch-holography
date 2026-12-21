"""On the received panels only. Read one full contact at a time."""

from pathlib import Path
from hashlib import sha256
import sys
import numpy as np
from .law import PANELS, LAW, settings, WIDTH, ARMS
from .node import require, mechanical
from .hour import turns, weigh
from .forecast import forecast
from .predict import predict
from .clocks import free, driven
from ..unison_opposed.wave import E, Z, align
from ..unison_return_field.replay import delivered
from ..unison_tally.meters import OPEN, OTHER
from ..chime import memory, sphere
import json


def read(info, tape, name, arm):
    require(name in ("spindle", "loom") and arm in ARMS, "preparation")
    lab = tape["lab"]
    rows, n, _ = lab.shape
    out = dict(rows=rows)
    if rows < 4:
        return out, {}
    near, rev, where, dist = align(info, lab, WIDTH)
    if dist is None:
        return out, {}
    where = np.vstack([(lab[:, :, -WIDTH] == 0).argmax(0), where])
    require(np.all(where == where[:, :1]), "ack")
    here = np.arange(n)
    panel = lab[where, here, -24:] * 1.0e-6
    marks = lab[where, here, -WIDTH]
    unit = lab[:, :, OTHER].max(0) - lab[:, :, OPEN].max(0)
    require(np.all(np.diff(marks[1:], axis=0) == unit), "calibration")
    y = panel[:, :, 0]
    e = panel[:, :, 1:3].sum((1, 2))
    phase = (panel[:, :, 3] + 1j * panel[:, :, 4]).sum(1)
    start = panel[0, :, 5]
    reference = np.zeros(n)
    reference[[0, near[0, 0]]] = 0.5
    require(np.array_equal(start, reference) and not panel[1:, :, 5].any(), "opening")
    require(not (panel[:, :, :3] < 0).any(), "positive")
    require(
        np.all(np.sum(y > 0, axis=1) <= 2) and max(abs(y.sum(1) - 1)) <= 2 * E,
        "compact",
    )
    require(max(abs(abs(phase) - 1)) <= 2 * Z, "pilot")
    i, k = np.where(here[:, None] < near)
    j = near[i, k]
    t, x, g, h, m, breaks = [panel[:, i, k + 6 + 3 * c] for c in range(6)]
    for c, v in enumerate([t, x, g, h, m, breaks]):
        sign = -1 if c in [1, 2, 3] else 1
        require(np.all(v == sign * panel[:, j, rev[i, k] + 6 + 3 * c]), "orientation")
    require(max(abs(t.sum(1) - 1)) < 5 * E, "exposure")
    require(
        max(abs(phase[1:] - phase[:-1] * np.exp(-1.0j * m.sum(1)[1:]))) < 4 * Z + 4 * E,
        "tone",
    )
    moved = np.diff(y, axis=0, prepend=start[None, :])
    divergence = np.zeros_like(y)
    for c in range(len(i)):
        divergence[:, i[c]] -= x[:, c]
        divergence[:, j[c]] += x[:, c]
    require(np.max(abs(moved - divergence)) < 7 * E, "charge")
    charges = [q for q in (-1, 0, 1) if abs(g - h - q * x).max() <= 3 * E]
    require(charges, "charge sign")
    q = charges[0] if len(charges) == 1 else None
    W = 0.5 * ((g - h) * (g + h)).sum(1)
    margin = np.sort(E * (abs(g) + abs(h) + E), axis=1)[:, -2:].sum(1) + 1.0e-9
    require(np.all(abs(np.diff(e) - W[1:]) <= margin[1:] + 8 * E), "ledger")
    # Independent strength test on old meter after removing the static charge.
    close = tape["close"][where[:, i], memory.chart(info)[2][i, k]]

    stock = sphere._codes(info).reshape(n, rows, 3).transpose(1, 0, 2).astype(int)[
        where, here, -1
    ] // 3 % 3 - np.asarray(info["initial_loads"], int)
    extra = y - start
    diff = extra[:, i] - extra[:, j]
    N = (extra**2).sum()
    if N > 0:
        out.update(
            beta=float(((diff * close).sum() - (extra * stock).sum()) / N),
            se=float(np.sqrt((diff**2).sum() * 3) / N),
        )
    out.update(
        charge=charges,
        reached=int((y > 0).any(0).sum()),
        farthest=int(dist[0, (y > 0).any(0)].max()),
        Wup=int((W > margin).sum()),
        Wdown=int((W < -margin).sum()),
        energy=[float(e.min()), float(e.max())],
    )

    if arm in ("charged", "reverse"):
        events = list(turns(near, marks, unit, y, g, h, i, j))
        out["whole"] = weigh(events, marks)
        out["future"] = forecast(events, marks, unit, name, y, g, h, e, phase)
    if arm in ("charged", "reverse", "fast", "driven"):
        require(q in (-1, 1), "moving charge")
        out["clock"] = driven(name, marks, unit, phase, g, h, x, t, m, breaks, i, j)
        out["junction"] = mechanical(
            t, x, g, h, breaks, i, j, marks, unit, q, y, e, phase, W, margin
        )
        out["test"] = predict(
            near, marks, unit, name, t, x, g, h, breaks, i, j, y, e, phase
        )
    else:
        require(0 in charges, "free")
        out["free"] = free(name, y, e, phase, marks, unit, dist)
    return out, {}


def main(root, panels):
    pins = json.loads(Path(__file__).with_name("manifests.json").read_bytes())
    for panel in panels:
        folder = root / panel
        data = {}
        for name in ("spindle", "loom"):
            fingerprint = sha256(
                (folder / name / "manifest.json").read_bytes()
            ).hexdigest()
            print(
                panel,
                name,
                fingerprint,
                "original" if fingerprint == pins[panel][name] else "different replay",
                flush=True,
            )
        for name, key, spec, a, b in delivered(folder, LAW, settings(panel), read):
            data[name + key] = a
            print(
                name,
                key,
                a["rows"],
                a.get("future", {}).get("counts", {}).get("predicted"),
                flush=True,
            )
        (folder / "observations.json").write_text(
            json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )


if __name__ == "__main__":
    main(Path(sys.argv[1]), sys.argv[2:] or PANELS)
