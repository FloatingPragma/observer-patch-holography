"""Ask the outermost holder about charge after one of three companion records."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import charge_anchor as c
from ..row_13.joint_rates import replay

p, f = c.p, c.f
UNIT = 10**12
VERIFY = replay("joint", "release", "probes")


def effects(data, a):
    tag = c.m.receiver()
    amplitudes = tag @ a.reshape(-1, 5, 6) / np.sqrt(6)
    # For each interior, outcomes lists the inner then the outer companion.
    items = list(c.m.outcomes(data, amplitudes))
    assert [k for k, _, _ in items] == ["N1", "N2", "N3", "P1", "P2", "P3"]
    both = np.array([[v.conj().T @ v for v in (x[::2], x[1::2])] for _, x, _ in items])
    pair = both[[0, 3]]
    np.testing.assert_allclose(pair[0, 0], pair[0, 1], atol=1e-14, rtol=0)
    return dict(
        hidden=pair.sum(1),
        inner=pair[:, 0],
        outer=pair[:, 1],
        pooled=both.reshape(2, 3, 2, 6, 6).sum((1, 2)),
    )


def rates(h, density):
    return np.rint(UNIT * np.einsum("ij,ji->", h, density).real).astype(int).item()


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    anchor = Path(c.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(anchor)
    raw = Path(f.__file__).with_suffix(".json").read_bytes()
    assert sha256(raw).hexdigest() == ref["filtered_sha256"]
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    first = Path(p.__file__).with_suffix(".json").read_bytes()
    assert sha256(first).hexdigest() == json.loads(raw)["protected_sha256"]
    assert all(json.loads(first)[k] == v for k, v in chart.items())
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert f.ANGLE == 1.82 and f.PASSES == 3
    data, launch = p.layout()
    a = p.prepare(data, launch)[0]
    g = effects(data, a)
    rho = {k: v @ v / 6 for k, v in g.items()}
    rho["recorded"] = rho["inner"] + rho["outer"]
    rho["reset"] = np.array([np.eye(6) / 6] * 2)
    probes = {
        k: np.rint(p.UNIT * p.measure(v)).astype(int).tolist()
        for k, v in g.items()
        if k != "pooled"
    }
    y = f.fourth_bank(data, f.filtered(data, a))
    release = {k: [rates(y.conj().T @ y, h) for h in v] for k, v in rho.items()}
    # Only layer 2 touches the final holder, so stop just after it.
    mask = data[3][:, -2] == -1
    np.testing.assert_array_equal(mask, data[0][:, -1] == 1)
    step = p.advance(data)
    stops = [0, *range(3, 121, 4)]
    joint = {k: [] for k in rho}
    for n in range(stops[-1] + 1):
        if n in stops:
            out = y.reshape(-1, 5, 6)[mask].reshape(-1, 6)
            yes = out.conj().T @ out
            for k, v in rho.items():
                joint[k].append([rates(yes, h) for h in v])
        if n < stops[-1]:
            step(y, n)
    return dict(
        manifest=ref["manifest"],
        anchor_sha256=sha256(anchor).hexdigest(),
        holders=chart["holders"][-2:],
        stops=stops,
        columns=["N", "P"],
        unit=UNIT,
        release=release,
        joint=joint,
        probe_unit=p.UNIT,
        probes=probes,
    )


if __name__ == "__main__":
    p.e.cli(read, __file__, verify=VERIFY)
