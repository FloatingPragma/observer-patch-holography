"""Receive the sealed histories and test the two routes on fresh detector draws."""

import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ....unison import observer, versions
from ....unison_loom import balance
from ... import trial_booking as booking
from ...causal_clock import records
from .confirm import ARMS, HERE

WINDOWS = ((202, 217), (218, 249), (250, 284), (285, 316), (202, 316))
HOMES = (494, 0)
METERS = ("close", "rate")


def receive(base, arm, pin):
    folder = base / arm
    for name in booking.FILES:
        if booking.digest(folder / name) != pin["files"][name]:
            raise ValueError("different run")
    log = json.loads((folder / "home.json").read_bytes())
    with (
        np.load(folder / "pass.npz") as data,
        np.load(folder / "versions.npz") as saved,
    ):
        tape, book = dict(data), dict(saved)
    versions.audit(log, tape, book)
    prior = readings = signs = None
    receipts = []
    for who in HOMES:
        info, reports, hands, seal = observer.delivered(
            log, tape, book, who, corner_bundle=True
        )
        if info["passes"] != 316 or "lab" in reports or "seed" in info:
            raise ValueError("unplanned preparation")
        if receipts:
            if info != prior or receipts[0]["active_sha256"] != seal["active_sha256"]:
                raise ValueError("inconsistent records")
            for k in reports:
                np.testing.assert_array_equal(reports[k], readings[k])
            np.testing.assert_array_equal(signs, hands)
        prior, readings, signs = info, reports, hands
        receipts.append(seal)
    return info, reports, receipts


def current(info):
    mesh = records.reader.layout(info)
    words = records.words(info, mesh)
    return words[:, :, 2] - words[:, :, 0]


def unpack(pilot, repeat):
    archive, pins, source = {}, {}, {}
    for tag, path in (("pilot", pilot), ("new", repeat)):
        meta = json.loads((path / "manifest.json").read_bytes())
        if tag == "new" and meta["plan"] != booking.digest(HERE / "PLAN.md"):
            raise ValueError("changed plan")
        for a in ARMS:
            name = tag + a
            info, reports, pins[name] = receive(path, a, meta["arms"][a])
            if tag == "pilot":
                source[a] = info
            else:
                if info != source[a]:
                    raise ValueError("different transactions")
                for k in ("lo", "hi"):
                    np.testing.assert_array_equal(reports[k], archive["pilot" + a][k])
            archive[name] = reports
        for k in METERS:
            np.testing.assert_array_equal(
                archive["pilot100"][k], archive["pilot110"][k]
            )
    if source["100"] != source["110"]:
        raise ValueError("blank moved")
    return source, archive, pins


def graph(info, delta):
    D, _ = balance.design(info)
    C = balance.loops(info, D)
    edges = np.nonzero(C)[1].reshape(len(C), 2)
    dist = shortest_path(
        csr_matrix(abs(C).T @ abs(C)), directed=False, unweighted=True
    ).astype(int)
    t, e = np.nonzero(delta)
    spans = dist[edges[e]].min(axis=1)
    reach = spans.min(axis=0)
    loop = (spans + t[:, None] + 2).min(axis=0)
    close = loop[edges].min(axis=1)
    np.minimum.at(close, e, t + 1)
    cuts = {
        str(h): dict(rate=info["faces"][h], close=np.flatnonzero(D[h]).tolist())
        for h in HOMES
    }
    cuts["far"] = dict(
        rate=np.flatnonzero(reach >= 10),
        close=np.flatnonzero(reach[edges].min(1) >= 10),
    )
    return D, C, dict(rate=loop, close=close), cuts


def causal(source, archive):
    delta = current(source["000"]) - current(source["100"])
    t, e = np.nonzero(delta)
    if (t.min(), t.max()) != (198, 200):
        raise ValueError("different interval")
    D, C, bounds, cuts = graph(source["000"], delta)
    z = archive["pilot000"]
    w = archive["pilot100"]
    gap = {m: z[m] - w[m] for m in METERS}
    contour = -C[:, 136] + C[:, 297] - C[:, 444]
    np.testing.assert_array_equal(contour, delta.sum(0))
    out = dict(changed=[[int(i + 1), int(j), int(delta[i, j])] for i, j in zip(t, e)])
    for m, lower in bounds.items():
        size = abs(gap[m])
        if size.ndim == 3:
            size = size.max(2)
        before = np.arange(1, 317)[:, None] < lower
        if np.any(size[before]):
            raise ValueError("field outside causal cut")
        at = size[lower - 1, np.arange(len(lower))]
        out[m] = dict(
            first=int(lower.min()),
            last=int(lower.max()),
            checked=int(before.sum()),
            changed=int(np.count_nonzero(at)),
            above_nano=int((at > 1.0e-9).sum()),
        )
    g = (2 * gap["rate"][:, :, 1] - 3 * gap["rate"][:, :, 3]) / 5
    flux = gap["close"]
    out["divergence"] = float(abs(flux[200:] @ D.T).max())
    out["balance"] = float(
        abs((delta - (g * (2 / abs(C).sum(0))) @ C.T).cumsum(0) - flux).max()
    )
    if max(out["balance"], out["divergence"]) > 1.0e-9:
        raise ValueError("charge or flux lost")
    return out, cuts


def contrast(x, begin, end):
    """Columns are calibration A,B and the three withheld histories A,B,B'."""
    sl = slice(begin - 1, end)
    a, b, *new = x[:, sl]
    d, m = a - b, (a + b) / 2
    norm = np.linalg.norm(d.ravel())
    if norm == 0:
        raise ValueError("no template")

    def score(value):
        return float((d * value).sum() / (np.sqrt(6) * norm))

    strength = float(norm / np.sqrt(6))
    return dict(
        expected=strength,
        single=[score(u - m) for u in new],
        pair=score(new[0] - new[1]),
        blank=score(new[1] - new[2]),
    )


def table(x):
    d = x[0, 284:] - x[1, 284:]
    before = x[2:, 166:198]
    z = [
        (d * (a - b)).sum() / (np.sqrt(6) * np.linalg.norm(d.ravel()))
        for a, b in zip(before, before[1:])
    ]
    return dict(
        width=x.shape[2],
        earlier=z,
        windows={f"{a}-{b}": contrast(x, a, b) for a, b in WINDOWS},
    )


def run(pilot, repeat):
    source, archive, receipts = unpack(pilot, repeat)
    gate, cuts = causal(source, archive)
    out = dict(receipts=receipts, support=gate, groups={})
    local = {}
    for site, ids in cuts.items():
        out["groups"][site] = {}
        for m, indices in ids.items():
            x = np.array(
                [
                    archive[n][m][:, indices]
                    for n in ["pilot000", "pilot100", "new000", "new100", "new110"]
                ]
            )
            out["groups"][site][m] = table(x)
            if site != "far":
                local[f"{site}_{m}"] = x
    return out, local


if __name__ == "__main__":
    data, raw = run(*map(Path, sys.argv[1:]))
    (HERE / "scores.json").write_text(
        json.dumps(data, indent=1, allow_nan=False) + "\n"
    )
    np.savez_compressed(HERE / "local.npz", **raw)
    for name, row in data["groups"].items():
        for meter, panel in row.items():
            print(name, meter, panel["windows"]["285-316"])
