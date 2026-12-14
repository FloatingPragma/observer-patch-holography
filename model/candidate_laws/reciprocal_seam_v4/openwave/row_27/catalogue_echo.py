"""Time a two-way intervention on the twelve registered three-home preparations."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..row_02 import launch_floor as lf
from ..rest_reference import energy_index as index

OUT = Path(__file__).with_suffix(".json")
SETTINGS = list(product((0, 1), repeat=2))


def meter(s):
    early, late = (v for _, v in s.edges)
    label = s.initial[early]
    return (
        early,
        late,
        label,
        (np.array(s.words)[:, [early, late]] == label).astype(float),
    )


def trial(gates, questions, replier, first, second):
    rho = np.diag([1.0, 0, 0, 0, 0, 0])
    reports = []
    for t in range(1, replier + 4):
        gate = gates[(t - 1) % 2]
        rho = gate @ rho @ gate.conj().T
        reports.append(rho.diagonal().real @ questions)
        # A binary record preserves coherence inside each answer.
        if (first and t == 1) or (second and t == replier):
            hit = questions[:, int(t == replier)]
            rho *= hit[:, None] == hit
    return np.array(reports)


def readings(s):
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    early, late, label, questions = meter(s)
    rows = {}
    for delay in [4, 6]:
        rates = np.array([trial(gates, questions, delay, *bits) for bits in SETTINGS])
        # All attempts. The outbound receiver is checked before any return mark.
        outbound = rates[[0, 2], :delay, 1]
        inbound = rates[:, delay:, 0]
        rows[str(delay)] = dict(
            remote_unmarked_marked=outbound.tolist(),
            home_00_01_10_11=inbound.tolist(),
            first_leg=float(outbound[1, 3] - outbound[0, 3]),
            first_return=float(np.array([1, -1, -1, 1]) @ inbound[:, -1]),
        )
    return dict(
        sender="AHB"[early], replier="AHB"[late], label=int(label), appointments=rows
    )


def run():
    base = lf.ROOT
    files = [
        base / p
        for p in [
            "slice202/long_13952.json",
            "rest_reference/energy_index.json",
            "consensus/lapse.json",
        ]
    ]
    source, meta, measure = map(lambda path: json.loads(path.read_bytes()), files)
    hashes = {p.name: sha256(p.read_bytes()).hexdigest() for p in files}
    assert all(measure["inputs"][p.name] == hashes[p.name] for p in files[:2])
    manifest = base / "slice202/receipts/level202-r13952/manifest.json"
    pin = sha256(manifest.read_bytes()).hexdigest()
    assert (
        pin
        == source["manifest_sha256"]
        == meta["manifest_sha256"]
        == measure["level_202_manifest"]
    )
    groups = index.duration_panels(files[1].read_bytes(), meta["groups"], measure)
    data = {}
    for group, panels in groups.items():
        pair = next(e for e in source["examples"] if e["panels"] == list(panels))
        for key, calibration in panels.items():
            p = source["panels"][key]
            assert p["gate_reference"] == calibration["gate_reference"]
            assert p["write_AH"] == meta["groups"][group]["write_AH"]
            s, _ = lf.setup(p)
            data[key] = dict(
                group=group,
                example_A_H_B=pair["owners"],
                gate=p["gate_reference"],
                excess_per_sweep=calibration["conserved_duration_excess_interval"],
                **readings(s),
            )
    assert set(data) == set(source["panels"])
    return dict(
        manifest_sha256=pin, inputs=hashes, groups=measure["groups"], panels=data
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
