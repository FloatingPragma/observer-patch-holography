"""Can the two-band receiver separate marked-pair exchange from a live bridge?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from . import transfer_scale as m


def visit(v, bonds, f):
    # Only the odd price of a direct marked-pair contact changes.
    i = np.asarray(bonds)
    j = i + 1
    left, right = v[j, i], v[i, j]
    m.c.visit(v, bonds, f)
    phase = np.exp(-1j * f * (i >= 100))
    v[j, i], v[i, j] = phase * right, phase * left
    if 99 in bonds:
        k = bonds.index(99)
        h = np.pi / 2 * np.array([[1, -1], [-1, 1]]) + np.diag([0.0, f])
        v[100, 99], v[99, 100] = expm(-1j * h) @ np.array([left[k], right[k]])


def flight(d, u, layers, meter, changed):
    prefix = m.c.m.p.step.schedule(layers, m.N - 1)[2]
    v = np.outer(m.c.m.prepare(d, 46)[0], m.packet(meter))
    for g in prefix[::-1]:
        m.c.m.layer(v, g, True)
    for n in range(1, 84):
        for g in layers:
            (visit if changed else m.c.visit)(v, g, 8 * m.c.CHI * u)
        if n in (80, 83):
            w = v.copy()
            for g in prefix:
                m.c.m.layer(w, g)
            assert abs(m.norm(w) - m.norm(m.packet(meter))) < 1e-12
            yield w


def quarter(a, b):
    # Pad every miss with half credit, including a failed first meter.
    return (m.norm(a - 1j * b) + 1 - m.norm(a) - m.norm(b)) / 2


def ports(v):
    a, b = m.rank(v)
    even = 0
    rates = []
    for lo, hi in m.BINS:
        # One separate, calibrated loading control using the original +pitch bins.
        i, j = m.select(m.c.SETTINGS[1], lo, hi)
        even += m.norm(a[i, j] + b[i, j]) / 2
        i, j = np.where(
            (abs(m.KL)[:, None] <= 12)
            & ((abs(m.KR) >= lo) & (abs(m.KR) <= hi))[None, :]
        )
        rates.append(quarter(a[i, j], b[i, j]))
    return dict(
        even=even, bands=rates, all_pairs=quarter(np.triu(v, 1), np.triu(v.T, 1))
    )


def read(mounted=False):
    source = Path(m.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(source)
    chart = m.c.m.p.step.wire(mounted)
    assert chart["manifest_sha256"] == ref["manifest_sha256"]
    assert m.BINS == ref["bins"] and ref["held_counts"] == 400
    runs = []
    for d in m.c.SETTINGS:
        for meter in (True, False):
            for u in (0, 1, -1):
                for changed in (False, True):
                    held, w = flight(d, u, chart["layers"], meter, changed)
                    if not changed or not u:
                        prior = next(
                            row
                            for row in ref["runs"]
                            if (
                                row["d"],
                                row["incoming_meter"],
                                row["u"],
                                row["full_swap"],
                            )
                            == (d, meter, u, changed)
                        )
                        for new, old in zip(
                            m.readout(w, d), prior["ports"], strict=True
                        ):
                            assert all(abs(new[k] - old[k]) < 1e-12 for k in old)
                    runs.append(
                        dict(
                            d=d,
                            meter=meter,
                            u=u,
                            full=changed,
                            stop415=ports(w),
                            stop400=ports(held),
                        )
                    )
    return dict(
        release=chart["release"],
        manifest_sha256=chart["manifest_sha256"],
        transfer_sha256=sha256(source).hexdigest(),
        runs=runs,
    )


if __name__ == "__main__":
    cli(read, __file__)
