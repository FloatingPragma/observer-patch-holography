"""Boundary-insensitive ordered displacement at the final Collider stop."""

import json
from math import exp
from pathlib import Path

import numpy as np

from ...research.free_records.box import cli


def frontier(layers):
    # An exterior gate can first matter once a launch has reached that end.
    support = set(range(12, 19)) | set(range(25, 32))
    affected = set()

    def spread(s, m):
        return s.union(*(set((j, j + 1)) for j in m if s.intersection((j, j + 1))))

    for m in layers:
        affected = spread(affected | (support & {0, 43}), m)
        support = spread(support, m)
    return sorted(affected)


def run(q, layers):
    x, y = np.indices((44, 44))
    amplitude = np.where(
        (abs(x - 15) < 4) & (abs(y - 28) < 4),
        np.cos(np.pi * (x - 15) / 8)
        * np.cos(np.pi * (y - 28) / 8)
        / 4
        * np.exp(1j * (x - y + 13) * q),
        0,
    )
    v = np.array([amplitude, amplitude])
    # Upper triangle only. Single occupation rotates and double occupation
    # receives the determinant phase only in the free control.
    for layer in layers:
        for j in layer:
            for m in [v[:, :j, j : j + 2], v[:, j : j + 2, j + 2 :].transpose(0, 2, 1)]:
                m += ((1 + 1j) / 2) * (m[:, :, ::-1] - m)
            v[1, j, j + 1] *= -1j
    p = abs(v) ** 2
    assert np.allclose(p.sum(axis=(1, 2)), 1, rtol=0, atol=1e-13)

    def compare(f):
        a, b = (p * f).sum(axis=(1, 2))
        return dict(registered=float(a), free=float(b), difference=float(a - b))

    u, w = x.clip(12, 31), y.clip(12, 31)
    return dict(
        gap=compare(y - x),
        left=compare(u),
        right=compare(w),
        clipped=compare(w - u),
        both_beyond_centres=compare((x < 15) & (y > 28)),
    )


def read(mounted=False):
    data = json.loads(Path(__file__).with_name("headon.json").read_text())
    if mounted:
        from ..local_energy import binding

        trace = binding.apparatus(True)
        assert trace["manifest_sha256"] == data["manifest_sha256"]
        assert (
            trace["sites"][:44] == data["sites"]
            and trace["priority"][:43] == data["priority"]
        )
    layers = data["layers"] * 12
    assert len(layers) == 60
    f = frontier(layers)
    assert set(f).isdisjoint(range(12, 32))
    rows = {}
    for r in data["runs"]:
        if r["direction"] != "inward":
            continue
        den = r["denominator"]
        z = run(np.pi / den, layers)
        first, last = r["records"][1], r["records"][-1]
        assert first["count"] == 5 and last["count"] == 60
        for tag in ("registered", "free"):
            assert abs(z["gap"][tag] - last[tag]["gap"]) < 2e-11
        z["closing_rate_first_five"] = (13 - first["registered"]["gap"]) / 5
        z["ends"] = last["registered"]["ends"]
        rows[str(den)] = z
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        boundary_reach=f,
        rows=rows,
        copies_per_arm=100000,
        mean_error=0.1,
        family_tail=8 * exp(-2 * 100000 * (0.1 / 19) ** 2),
    )


if __name__ == "__main__":
    cli(read, __file__)
