"""Balanced intervals made with finite selective colour returns."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise
import json
from math import cos, log1p, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np

from .. import read as parent
from ....beat import measure as beat

HERE = Path(__file__).resolve().parent
ref = parent.ref
ball = parent.ball
A, B, R = ref.A, ref.B, ref.R
DEPTH = 100
GAP = (5 - sqrt(5)) / 2
AREA = 1.6309682414
OTHER = 1.633991


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def panel(root):
    fixed = ball.path(root)
    raw = ball.pilot.mv.r.PORTS
    assert digest(raw) == fixed["ports"]
    rows = dict(json.loads(raw.read_bytes()))
    g = nx.Graph((a, b) for a in rows for b, _, s in rows[a] if s != 3 and b in rows)
    sites = fixed["sites"]
    w = fixed["reserve"][0]
    tree = nx.Graph((x, y) for x, y, _ in fixed["fields"])
    labels = dict(zip(sites + fixed["reserve"], [1, 1, 2, 1, 1, 1, 5, 5], strict=True))

    # Start at j with the same w and avoid other reserved stocks.
    def extend(route):
        if len(route) == DEPTH + 1:
            return route
        for v in sorted(set(g[route[-1]]) - set(labels) - set(route)):
            path = extend(route + [v])
            if path:
                return path
        return None

    route = extend([sites[-1], w])
    tree.add_edges_from(pairwise(route))
    labels.update(dict.fromkeys(route[2:], 1))
    # Park a negative stock near the middle of each extra three colours.
    leaves = []
    for i in range(3, len(route), 3):
        _, a, b = min(
            (abs(i - j), a, b)
            for j, a in enumerate(route[2:], 2)
            for b in g[a]
            if b not in labels
        )
        tree.add_edge(a, b)
        labels[b] = 5
        leaves.append([a, b])
    flux = ball.pilot.act.gate.fields(tree, labels)
    for a, b, f in fixed["fields"]:
        assert flux[a, b] == f
    for (x, y), f in flux.items():
        assert g.has_edge(x, y)
        assert np.array_equal(ref.swap(f), ref.swap(0))
    for v, label in labels.items():
        assert (
            sum((int(x == v) - int(y == v)) * f for (x, y), f in flux.items())
            == ball.CHARGE_THIRDS[label]
        )
    return dict(
        chain=route,
        negative_leaves=leaves,
        owners=len(tree),
        largest_flux=max(map(abs, flux.values())),
        base_cost=str(Q(sum(f * f for _, _, f in fixed["fields"]), 36)),
        parked_cost=str(Q(sum(f * f for f in flux.values()), 36)),
    )


def backward(k):
    """Pull the final R projector back through the one-R subspace."""
    gate = ref.exchange(pi / 3)
    active = [3 * R + A, 3 * A + R]
    pair = gate[np.ix_(active, active)]
    ray = np.eye(k + 1, dtype=complex)[-1]
    for i in reversed(range(k)):
        ray[i : i + 2] = pair.conj().T @ ray[i : i + 2]
    return ray


def hand(n):
    z = GAP * beat.STEP * n
    return ball.vector([1 / 6 + x / (4 * sqrt(3)) for x in (cos(z), sin(z))])


def scale(k, coefficient=4):
    p = Q(1, 4**k)
    lost = coefficient * p * (1 - p)
    ds = -log1p(-float(lost))
    ray = backward(k)
    far = abs(ray[0]) ** 2
    np.testing.assert_allclose(far, float(p), rtol=1e-12, atol=0)
    loss_at_ports = coefficient * far * abs(ray[1:]) ** 2
    np.testing.assert_allclose(sum(loss_at_ports), float(lost), rtol=1e-12, atol=0)
    # Each chain pays pi/3 forward and 5pi/3 inverse on each link,
    # twelve signed pi/6 pulses at the end. Two b-j swaps cost 12.
    duty = 24 * k + 36

    def duration(area):
        return 2**202 * sqrt(5 * area / pi) * ds

    result = dict(
        length=k,
        loss=str(lost),
        log_interval=ds,
        proper_ticks_if_calibrated=round(duration(AREA), 8),
        comparison_ticks=round(duration(OTHER), 8),
        paid_sixths=duty,
        scheduled_hand=hand(duty),
        rejection_per_attempt=float(2 * lost / 3),
        expected_trials_per_rejection=float(3 / (2 * lost)),
    )
    if k <= 2:
        result["active_weight"] = str(1 - lost)
        result["to_reference"] = str(Q(16, 75) * (1 - lost))
    return result


def record(root=None):
    previous = parent.HERE / "record.json"
    src = json.loads(previous.read_bytes())
    assert src == parent.read()
    beat_file = beat.HERE / "record.json"
    assert beat.record() == json.loads(beat_file.read_bytes())
    archive = json.loads(beat.ARCHIVE.read_bytes())
    (entry,) = [row for row in archive["selected"] if row["exposure"]]
    assert entry["id"] == src["path"][1]
    observations = [
        dict(sixths=n, marks=entry["clicks"][2 * i : 2 * i + 2], means=hand(n))
        for i, n in enumerate(entry["exposure"])
    ]
    for sign, coefficient in [([1] * 6, 4), ([1] * 4 + [-1] * 2, 1)]:
        pulse = parent.drive(sign)
        assert abs(abs(pulse[R, R] - pulse[A, A]) ** 2 - coefficient) < 1e-12
    sizes = [1, 2, 96, 98, 100]
    reports = [scale(k) for k in sizes]
    for rep, key in zip(
        reports[:2], ["centre_all_positive", "centre_two_reversed"], strict=True
    ):
        old = src[key][1]
        assert float(Q(rep["active_weight"])) == old["fraction"]
        assert (
            ball.rounded(float(Q(rep["to_reference"])))
            == old["transitions"]["H"]["to_reference"]
        )
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        ports=src["ports"],
        parent_sha256=digest(previous),
        beat_sha256=digest(beat_file),
        archive_sha256=digest(beat.ARCHIVE),
        aperture=panel(root),
        held_contact=[entry["id"], entry["contact"]],
        archived_hand=observations,
        first_log_ratio=src["required_duration_ratio"],
        relative_mode_gap=ball.rounded(GAP),
        pixel_and_comparison=[AREA, OTHER],
        all_positive=reports,
        two_reversed=scale(96, 1),
        far_record_copied=scale(96, 2),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2, allow_nan=False))
