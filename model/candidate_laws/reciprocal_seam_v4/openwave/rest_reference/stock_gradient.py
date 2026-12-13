"""Measure two spatial differences of an additive price on the catalogue triple."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...research.free_records.box import cli
from . import charge_lift as c


def panel(ref):
    s, _ = c.r.c.launch_floor.setup(ref["setting"])
    h, _, _ = c.r.c.lapse.visits(s)
    occupied = (np.array(s.words) != 0).astype(float)
    visits = []
    for gen, (_, leaf), perm in zip(h, s.edges, s.swaps, strict=True):
        word = [4, 5, 5]
        word[leaf] = 0
        i = s.words.index(tuple(word))
        assert s.electric[i] == s.electric[perm[i]]
        controls = {}
        for name, mu in (
            ("registered", (0, 0, 0)),
            ("common", (0.2, 0.2, 0.2)),
            ("signed", (0, 0.5, -0.5)),
        ):
            after = expm(-1j * (gen + np.diag(occupied @ mu)))[:, i]
            p = float(abs(after[perm[i]]) ** 2)
            odd = float(np.linalg.norm(after - after[perm]) ** 2 / 4)
            controls[name] = dict(
                transfer=p,
                odd=odd,
                gradient=float(2 * c.r.G * (0.5 - odd) / p),
            )
        visits.append(dict(leaf=leaf, controls=controls))
    phases = np.reshape(ref["phase_per_sweep"], (2, 3))
    return dict(
        setting=ref["setting"], visits=visits, parity_sums=phases.sum(1).tolist()
    )


def read(mounted=False):
    if mounted:
        raise ValueError("Uses deposited calibration only")
    raw = Path(c.__file__).with_suffix(".json").read_bytes()
    doc = json.loads(raw)
    return dict(
        manifest_sha256=doc["manifest_sha256"],
        run=doc["run"],
        release=doc["release"],
        charge_lift_sha256=sha256(raw).hexdigest(),
        panels={key: panel(ref) for key, ref in doc["panels"].items()},
        common_price=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
