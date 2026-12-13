"""Self-referenced contact signs and visit increments on eligible three-home releases."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..consensus import lapse as l
from ..row_13.joint_rates import replay

UNIT = 10**10
ROOT = Path(__file__).resolve().parent.parent
TURNS = np.exp(2j * np.pi * np.arange(3) / 3)


def record(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def cycle(s):
    edges = []
    i = 0
    for k in [0, 1] * 3:
        j = int(s.swaps[k, i])
        edges.append([i, j, k])
        i = j
    assert i == 0 and len({e[0] for e in edges}) == 6
    # Reserve one edge moving the lower, using only the word labels.
    if 5 not in [s.words[i][0] for i in edges[-1][:2]]:
        edges = edges[1:] + edges[:1]
    return edges


def panel(data):
    s, _ = l.launch_floor.setup(data)
    h = [s._generator(layer) for layer in s.layers]
    gates = [expm(-1j * x) for x in h]
    edges = cycle(s)
    code = np.array([{0: 0, 4: 1, 5: 2}[w[0]] for w in s.words])

    def calibrate(a, b, g):
        y = (np.eye(6)[a] + np.eye(6)[b]) / np.sqrt(2)
        return record(
            [abs(g[b, a]) ** 2, *[abs((g @ (y * z**code))[a]) ** 2 for z in TURNS]]
        )

    cal = [calibrate(a, b, gates[k]) for a, b, k in edges]
    i, j, k = edges[-1]
    altered = h[k].copy()
    altered[j, j] += 0.025 * l.RATE
    held = calibrate(i, j, expm(-1j * altered))

    a = np.eye(6)[0]
    b = np.eye(6)[s.words.index((s.initial[2], *s.initial[:2]))]
    v = np.array([a, (a + 1j * b) / np.sqrt(2), (a - 1j * b) / np.sqrt(2)]).T

    def trial(weights):
        x = v.copy()
        pre = np.zeros((2, 3, 6))
        triplet = np.zeros((6, 3, 3))
        for weight in weights:
            for index, gate in enumerate(gates):
                pre[index] += weight * abs(x.T) ** 2
                for t, z in enumerate(TURNS):
                    y = gate @ (x * z ** code[:, None])
                    for r, (a, _, k) in enumerate(edges):
                        if k == index:
                            triplet[r, :, t] += weight * abs(y[a]) ** 2
                x = gate @ x
        return dict(before=record(pre), rates=record(triplet))

    return dict(
        code=code.tolist(),
        cycle=edges,
        calibration=cal,
        altered=held,
        first=trial([1]),
        delayed=trial(l.blind()),
    )


def ratio(row):
    p, r, *_ = np.array(row) / UNIT
    return 2 * (r - 0.5) / p


def recover(data, trial):
    """Read only directed local frequencies and address codes. Units of g."""
    pre = np.array(data[trial]["before"]) / UNIT
    rates = np.array(data[trial]["rates"]) / UNIT
    cal = data["calibration"]
    v = np.zeros(6)
    odd = np.full((2, 3), 0.5)
    for i, (a, b, k) in enumerate(data["cycle"]):
        if i < 5:
            v[b] = v[a] + ratio(cal[i])
        phase = TURNS ** (data["code"][a] - data["code"][b]) / 3
        ref = 2 * (np.array(cal[i][1:]) / UNIT @ phase)
        assert abs(ref) > 0.499
        odd[k] -= (rates[i] @ phase / ref).real
    return v, odd, pre @ v + 2 * odd


def read(mounted=False):
    files = [
        "rest_reference/energy_index.json",
        "consensus/lapse.json",
        "consensus/three_way.json",
        "slice202/long_13952.json",
    ]
    raw = [(ROOT / f).read_bytes() for f in files]
    hashes = [sha256(b).hexdigest() for b in raw]
    index, meter, archive, source = map(json.loads, raw)
    assert meter["inputs"]["energy_index.json"] == hashes[0]
    assert archive["inputs"]["lapse.json"] == hashes[1]
    assert archive["inputs"]["long_13952.json"] == hashes[3]
    pin = index["manifest_sha256"]
    assert pin == archive["manifest_sha256"] == source["manifest_sha256"]
    paths = [ROOT / "slice202/receipts/level202-r13952"]
    if mounted:
        paths.append(l.launch_floor.guide.MOUNT)
    for path in paths:
        assert sha256((path / "manifest.json").read_bytes()).hexdigest() == pin
    panels = {k: panel(v) for k, v in source["panels"].items()}
    assert len(panels) == 12 and panels.keys() == archive["panels"].keys()
    return dict(
        manifest_sha256=pin,
        inputs=dict(zip(files, hashes, strict=True)),
        issuers=index["statistics"]["releases"],
        unit=UNIT,
        panels=panels,
    )


verify = replay("panels")

if __name__ == "__main__":
    l.cli(read, __file__, verify=verify)
