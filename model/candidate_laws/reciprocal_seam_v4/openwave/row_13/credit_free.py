"""Read the price of a free double opening and its one-rung neighbours."""

import json
from math import hypot, sqrt
from pathlib import Path

import numpy as np

from . import credit_sector as credit

OUT = Path(__file__).with_suffix(".json")
SCALE = 10**18
G = credit.G
ROOT = hypot(G, 0.5)
t = credit.pc.idle.packed.t


def flight(side, slots):
    """Whole unobserved flight to D11, plus the N16 restricted launch map."""
    panel, _ = t.f.panel(side)
    lines = credit.pc.idle.lines
    src = lines.N_PHASE if side == "N" else lines.P_PHASE
    data, x = lines.lines(side, json.loads(src.read_bytes()))
    assert np.array_equal(data[0], panel.data[0])
    body, launch = t.extension(panel, side)
    w, _, _, cuts = body
    even = np.linalg.multi_dot([(np.eye(5) + panel.signs[j]) / 2 for j in (0, 2, 4)])
    i = np.argmax(even.diagonal())
    ray = even[:, i] / np.sqrt(even[i, i])
    ids = []
    if side == "N":
        seeds = set(credit.seeds("N", 16))
        ids = [i for i, y in enumerate(data[0]) if (0,) * 8 + tuple(y) in seeds]
        assert len(ids) == 8
    y = np.zeros((len(w), 5, 2 + len(ids)), complex)
    y[launch, :, :2] = x
    for j, i in enumerate(ids):
        y[launch[i], :, 2 + j] = ray
    transforms = [(np.eye(5) + s - 1j * (np.eye(5) - s)) / 2 for s in panel.signs]
    gates = [t.m.gate(k, body, transforms) for k in range(11)]
    r = (cuts**2).sum(1)
    phase = np.exp(-1j * r / 108)[:, None, None]
    for n in range(11):
        slot = n % 7 + 1
        if slots[443] == slot:
            assert not y[w[:, 0] != 0].any()
        y *= phase
        for k in np.flatnonzero(slots[444:] == slot):
            gates[k](y)
    assert np.flatnonzero(slots[443:] == 4).tolist() == [3, 6]
    return w, r, ray.conj() @ y, ray.conj() @ x[ids]


def words(side):
    left = ((0, 1, 1, 5), (0, 1, 5, 1)) if side == "N" else ((0, 4, 1, 1), (4, 0, 1, 1))
    right = ((1, 5, 1), (5, 1, 1)) if side == "N" else ((1, 1, 5),)
    middle = (1, 4, 1) if side == "N" else (4, 1, 1)
    return [a + (0,) + middle + (0,) + b for a in left for b in right]


def measure(side, w, r, y):
    # Read the two orders separately on one arm, energies on another.
    index = {tuple(row): i for i, row in enumerate(w)}
    ids = [index[z] for z in words(side)]
    peer = [index[z[:5] + (z[6], z[5]) + z[7:]] for z in words(side)]
    delta = 1 if side == "N" else -1
    assert (r[ids] == (14 if side == "N" else 40)).all()
    assert (r[peer] - r[ids] == delta).all()
    a, b = y[ids], y[peer]
    alpha = (ROOT + delta / 2) / G
    norm = hypot(1, alpha)
    upper = (a - alpha * b) / norm
    lower = (alpha * a + b) / norm
    # On N the other active turn exchanges C and L at equal squared flux.
    if side == "N":
        lower = (lower[:2] + lower[2:]) / sqrt(2)
    return dict(edge=a, peer=b, upper=upper, least=lower)


def probe(z):
    y = np.column_stack(
        (z, (z[:, 0] + z[:, 1]) / sqrt(2), (z[:, 0] + 1j * z[:, 1]) / sqrt(2))
    )
    return np.rint(SCALE * (abs(y) ** 2).sum(0)).astype(int).tolist()


def run(side, slots):
    w, r, y, source = flight(side, slots)
    amplitudes = measure(side, w, r, y)
    mid = 14.5 if side == "N" else 39.5
    result = dict(
        smallest=round(mid + G - ROOT, 12),
        upper_at_least=round(mid + G + ROOT, 12),
        original={k: probe(z[:, :2]) for k, z in amplitudes.items()},
    )
    if side == "N":
        result["G16"] = {k: probe(z[:, 2:] @ source) for k, z in amplitudes.items()}
        result["G16_transfer"] = {
            k: round(float(np.linalg.norm(z[:, 2:])), 12) for k, z in amplitudes.items()
        }
    return result


def report():
    homes, slots = credit.g.first.d.launch.n.chart()
    return dict(
        manifest=json.loads(credit.OUT.read_bytes())["manifest"],
        scale=SCALE,
        holders=homes[444:],
        stop=11,
        N=run("N", slots),
        P=run("P", slots),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
