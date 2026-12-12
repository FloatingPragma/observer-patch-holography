"""Separate Collider preparations with and without injected radiation noise."""

from pathlib import Path
import argparse
import json

import numpy as np

from ...experiments.visibility_calibration.measure import operations
from ..pair_response import measure as native
from ..released_kernel.measure import history, wave
from ..released_onset.acquire import integer, receiver, Q

HERE = Path(__file__).parent
# QR pivots on the cycle basis of the signed contact list, frozen across trials.
CONTACTS = [
    57,
    20,
    76,
    91,
    26,
    10,
    100,
    43,
    78,
    13,
    65,
    88,
    22,
    84,
    3,
    14,
    45,
    69,
    55,
    92,
    53,
    8,
    72,
    64,
    86,
    70,
]
# Source, receiver, cycles. A constant address uses only two records.
SETTINGS = [(1, 0, 0), (1, 2, 4), (1, 2, 16), (2, 0, 4), (2, 0, 16)]


def fringes(f, noise, signs):
    """Evolve displaced electric quadratures with Gaussian radiation added to c5."""
    d = np.eye(f.chart.S)[:, CONTACTS] * 3
    w = f.w[:, None]
    x0 = f.mode_kick(d) / w
    x, p = x0.copy(), np.zeros_like(x0)
    out = []
    i, j = np.triu_indices(len(CONTACTS), 1)
    for _ in range(2):
        p -= f.h * w * x
        x += f.h * p
        dx = x - x0
        nu = f.Om[:, None]
        v = (nu * dx + 1j * (p - f.h * w * dx / 2)) / np.sqrt(2 * native.KAPPA * nu)

        def read(z):
            return integer(np.exp(-(noise + 0.5) @ abs(z) ** 2))

        out.append([read(v), read(v[:, i] + v[:, j] * signs)])
    return out


def masks(gate, noise, source, target, cycles):
    """Trace the added random coherent displacement analytically after each drive."""
    words = [j for j in range(3) if j != source]
    arms = []
    for first in (0, 1):
        drive = wave(cycles, first) if cycles else [first] * 2
        a = history(gate, source, drive, (0, 0))
        b = history(gate, source, drive, [int(j == target) for j in words])
        visibility = np.exp(-noise @ abs(a[1] - b[1]) ** 2)
        arms.append(visibility * gate.inner(a, b))
    return integer(receiver(np.array(arms))[:, :3])


def produce(mounted):
    f, pairs, meta = native.preparation(
        native.LDC, native.MANIFEST if mounted else None
    )
    gate = native.Instrument(f, pairs)
    endpoints = f.chart.seams.tolist()
    signs = operations([endpoints[i] for i in CONTACTS])
    assert all(p["displacement"] == 3 for p in pairs)
    assert [p["owners"][0] for p in pairs] == [1, 10, 25]
    cases = {}
    assert np.all((f.w > 0) & (f.w <= 9))
    for key, noise in [("ground", 0 * f.w), ("high", f.w / 9), ("low", 1 - f.w / 9)]:
        cases[key] = dict(
            fringes=fringes(f, noise, signs),
            masks=[masks(gate, noise, *cfg) for cfg in SETTINGS],
        )
    return dict(
        provenance={
            k: v
            for k, v in meta.items()
            if k.endswith("sha256") and k != "design_sha256"
        },
        design_sha256=native.sha(HERE / "DESIGN.md"),
        denominator=Q,
        endpoints=endpoints,
        selected=CONTACTS,
        signs=signs.tolist(),
        pairs=gate.seams,
        settings=SETTINGS,
        cases=cases,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    active = produce(not args.archive_only)
    dest = HERE / "records.json"
    if args.write:
        with dest.open("x") as fd:
            fd.write(json.dumps(active, separators=(",", ":")) + "\n")
    prior = json.loads(dest.read_text())
    for k, bank in active.pop("cases").items():
        old = prior["cases"][k]
        for a, b in zip(old["fringes"], bank["fringes"], strict=True):
            np.testing.assert_allclose(
                np.concatenate(a), np.concatenate(b), atol=4, rtol=0
            )
        np.testing.assert_allclose(old["masks"], bank["masks"], atol=4, rtol=0)
    assert list(prior.pop("cases")) == ["ground", "high", "low"]
    assert json.loads(json.dumps(active)) == prior
    print(
        "Verified three preparations on the Collider, 702 settings and five phase pairs each."
    )
