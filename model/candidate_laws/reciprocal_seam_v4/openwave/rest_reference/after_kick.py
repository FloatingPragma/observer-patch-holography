"""Aligned pair impulse before and after a gap-flagged encounter."""

from hashlib import sha256
import json
import os
from pathlib import Path

import numpy as np

from ..row_02 import packet_kick as k
from ..row_13.joint_rates import replay
from . import outgoing as o

p = o.p
UNIT = 10**9
STOPS = (1, 8, 16, 32)
IMPULSES = (0, k.K, -k.K)


def score(a):
    return int(np.rint(UNIT * a))


def columns(pair, retained):
    # Keep all alternatives in the receiver's register. Dropping z coherently
    # would let different right-hand reports interfere.
    x, close = k.address()
    layers = [k.layer(p.N, t) for t in (0, 1)]
    data = [dict(sweeps=t, readings=[]) for t in (0, *STOPS)]
    for g in IMPULSES:
        v = np.exp(1j * g * x[:, None]) * pair
        w = v
        n = 0
        for row in data:
            while n < row["sweeps"]:
                w = layers[1] @ (layers[0] @ w)
                n += 1
            r = np.vdot(v, w)
            ports = [(retained + (a * r).real) / 2 for a in (1, -1, -1j, 1j)]
            rate = np.sum(abs(w) ** 2, axis=1)
            assert abs(rate.sum() - retained) < 1e-11
            row["readings"].append(
                dict(
                    centre=score(x @ rate),
                    close=score(rate[close].sum()),
                    ports=[score(z) for z in ports],
                )
            )
    return dict(accept=score(retained), stops=data)


def window(triple):
    _, _, z, xy, _, _ = p.join(2)
    y = p.coordinates(2)[1]
    m = np.zeros((len(y), p.N), complex)
    mask = z - y[xy] >= 10
    m[xy[mask], z[mask]] = triple[mask]
    return m


def read(mounted=False, ldc=None):
    raw = Path(o.__file__).with_suffix(".json").read_bytes()
    record = json.loads(raw)
    path = p.step.wire(mounted)
    assert record["manifest"] == path["manifest_sha256"] and len(path["layers"]) == 5
    assert (
        sha256(Path(p.__file__).with_suffix(".json").read_bytes()).hexdigest()
        == record["passage_sha256"]
    )
    incoming, outgoing = {}, []
    for row in record["results"]:
        assert row["sweep"] == 78
        v, target = o.release(row["split"], row["d"], row["sweep"], ldc)
        tag = "split" if row["split"] else "compact"
        if tag not in incoming:
            incoming[tag] = columns(target[:, None], 1)
        w = window(v)
        mu = np.vdot(w, w).real
        assert abs(mu - row["continuation"]["accepted"]) < 1e-11
        outgoing.append(dict(tag=tag, d=row["d"], **columns(w, mu)))
    return dict(
        manifest=record["manifest"],
        outgoing_sha256=sha256(raw).hexdigest(),
        unit=UNIT,
        pitch=k.K,
        incoming=incoming,
        outgoing=outgoing,
    )


def infer(panel):
    mu = panel["accept"] / UNIT
    rows = []
    for step in panel["stops"][1:]:
        n = step["sweeps"]
        x = np.array([j["centre"] for j in step["readings"]]) / UNIT / mu
        ports = np.array([j["ports"] for j in step["readings"]]) / UNIT / mu
        z = (ports[:, 0] - ports[:, 1]) + 1j * (ports[:, 2] - ports[:, 3])
        drift, angle = k.infer(n, k.K, x, z)
        rows.append(
            [
                n,
                drift,
                angle,
                min(abs(z)),
                min(j["close"] for j in step["readings"]) / UNIT,
            ]
        )
    return np.asarray(rows)


def verify(actual, expected):
    # Permit a single rounding unit for readings, keeping stop labels exact.
    for x, y in zip(actual["outgoing"], expected["outgoing"], strict=True):
        assert (x["tag"], x["d"]) == (y["tag"], y["d"])
    for doc in (actual, expected):
        for panel in [*doc["incoming"].values(), *doc["outgoing"]]:
            assert [r["sweeps"] for r in panel["stops"]] == [0, *STOPS]
    replay("incoming", "outgoing")(actual, expected)


if __name__ == "__main__":
    p.cli(lambda mounted: read(mounted, os.getenv("LDC_ROOT")), __file__, verify=verify)
