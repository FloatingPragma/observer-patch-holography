"""Separate U from vacancy at the opening, using a charged visitor already there."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ... import dynamics
from . import free_pair_gap as pair

OUT = Path(__file__).with_suffix(".json")
HALO = OUT.parents[3] / "reciprocal_seam/openwave/row_04/phase-aperture.json"
PIN = "de1d0a637387f348154a8cbeba6578b70a9e062789adac0b318fba2596782020"
X, Y, R = 1557806145, 1557806147, 1557806146
CONTACTS = [(Y, R), (X, Y)]


def circuit(side, visitor, target, reference=0):
    incoming = 0 if side == "N" else -3
    out = incoming + dynamics.CHARGE_THIRDS[visitor]
    guide = dynamics.Sector(CONTACTS, {X: visitor, Y: target, R: reference}, [0, out])
    assert dict(zip(guide.owners, guide.exterior, strict=True)) == {
        X: -incoming,
        R: 0,
        Y: out,
    }
    return guide


def return_rate(guide, n):
    return float(
        sum(
            p
            for word, p in guide.distribution(n).items()
            if dynamics.CHARGE_THIRDS[word[guide.owners.index(X)]] != 0
        )
    )


def joint(side, rows):
    """All attempts. Keep the two input columns coherent through the charge stop."""
    source = pair.N_PHASE if side == "N" else pair.P_PHASE
    (words, *_), psi = pair.lines(side, json.loads(source.read_bytes()))
    np.testing.assert_allclose(pair.t.gram(psi), np.eye(2), rtol=0, atol=1e-10)
    probes = np.array([[1, 0], [0, 1], [1, 1], [1, 1j]], complex).T
    probes[:, 2:] /= np.sqrt(2)
    launch = {}
    total = np.zeros((3, 2, 2), complex)
    for label in (1, 5):
        # Neither A nor B touches Y. Projecting at launch is algebra only.
        gram = pair.t.gram(psi[words[:, 0] == label])
        launch[str(label)] = np.diag(probes.conj().T @ gram @ probes).real.tolist()
        step = dynamics.Sector([(X, Y)], {X: 0, Y: label}, [-3 * (side == "P")])
        p = return_rate(step, 1)
        total += p * np.array([1, *rows[str(label)][0]])[:, None, None] * gram
    arrival, vacancy, upper = total
    return dict(
        input_sha256=sha256(source.read_bytes()).hexdigest(),
        charge_at_Y=launch,
        arrival=np.linalg.eigvalsh(arrival).tolist(),
        vacancy=np.linalg.eigvalsh(vacancy).tolist(),
        upper=np.linalg.eigvalsh(upper).tolist(),
        contrast=np.linalg.eigvalsh(upper - vacancy).tolist(),
    )


def report(with_lines=True):
    path = json.loads(OUT.with_name("front_gap.json").read_text())
    width = json.loads(OUT.with_name("neutral_width.json").read_text())
    raw = HALO.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    chart = json.loads(raw)
    assert chart["manifest_sha256"] == path["manifest"] == width["manifest"]
    sites = path["holders"][1:]
    assert sites[445:447] == [X, Y] and R not in path["holders"]
    ranks = {frozenset((i, j)): rank for i, j, rank, *_ in chart["gateways"]}
    priorities = [ranks[frozenset(edge)] for edge in CONTACTS]
    assert priorities == [32, 45]
    order = sorted(range(455), key=path["priorities"][1:].__getitem__)
    layers = dynamics._layers([(sites[i], sites[i + 1]) for i in order])
    slots = {order[k]: n for n, block in enumerate(layers, 1) for k in block}
    assert [slots[i] for i in (444, 445, 446)] == [2, 3, 4]

    answer = {}
    for m, side in enumerate(("N", "P"), start=1):
        p = width[side]["gap9_max"] + 1e-9
        floor = 0.705**2 * (1 - 4 * p * (1 + 1 / m)) - 0.000021
        rows = {}
        for visitor in (1, 5):
            rows[str(visitor)] = [
                [return_rate(circuit(side, visitor, target), n) for target in (0, 4)]
                for n in (4, 32)
            ]
        answer[side] = dict(vacancy_floor=floor, returns=rows)
        if with_lines:
            answer[side]["joint4"] = joint(side, rows)
    return dict(
        manifest=path["manifest"],
        chart=PIN,
        contacts=CONTACTS,
        ranks=priorities,
        stops=[4, 32],
        **answer,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
