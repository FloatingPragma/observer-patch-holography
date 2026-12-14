"""Two colour messages through both guards of the six-owner opening experiment."""

import argparse
from hashlib import sha256
from itertools import pairwise, product
import json
from pathlib import Path
from struct import unpack_from

import numpy as np

from ...dynamics import RATE, Sector
from ..row_26 import guard_pilot as pilot

OUT = Path(__file__).with_suffix(".json")
PATH = (1597173373, 1597173370, 1597173349, 1597173357, 1597173359)
RANK = (11, 4, 5, 13)
EDGES = tuple(e for _, e in sorted(zip(RANK, pairwise(PATH), strict=True)))
STOP = (6, 8)
J = np.array([0, 1, 1, 2])


def sources(mounted=False):
    p = pilot.BANK / "receipt.json"
    raw = json.loads(p.read_bytes())
    bank = json.loads(pilot.OUT.read_bytes())
    assert sha256(p.read_bytes()).hexdigest() == bank["source_sha256"][p.name]
    assert raw["manifests"] == bank["manifests"]
    rows = [r for r in raw["conditional_words"] if r["signs"] == [0, 0]]
    rows.sort(
        key=lambda r: tuple(r["opening"][raw["owners"].index(PATH[i])] for i in (1, 3))
    )
    for (private, shared), r in zip(product(range(2), repeat=2), rows, strict=True):
        assert r["opening"] == [0, 2, 0, shared, 2, private]
        assert (
            r["ordinary_weight"]
            == r["distinct_full_completions"]
            == 5 ** (private + shared)
        )
    assert sum(r["ordinary_weight"] for r in raw["conditional_words"]) == 132
    assert {tuple(sorted(edge)) for edge in EDGES} <= {
        tuple(sorted(edge)) for edge in raw["resident_guard_bond_energy"]["guard_bonds"]
    }
    if mounted:
        from ....reciprocal_seam.openwave.row_26.causal_stationarity.shared_birth_diamond import (
            ARCHIVE,
            MANIFESTS,
            enrolled_graph,
            mounted_rows,
        )

        for radius in (3000, 7904):
            key = f"level202-r{radius}"
            assert raw["manifests"][key] == MANIFESTS[key]
            row = mounted_rows(ARCHIVE, radius)
            peers = enrolled_graph(row)
            for edge, k in zip(pairwise(PATH), RANK, strict=True):
                for a, b in (edge, edge[::-1]):
                    ids, raw_row = row(a)
                    assert b in peers(a).values()
                    assert unpack_from("<H", raw_row, 8 + 2 * ids.index(b))[0] == k
    return dict(
        release=raw["release"],
        manifests=raw["manifests"],
        receipt_sha256=bank["source_sha256"][p.name],
        path=list(PATH),
        priorities=list(RANK),
        openings=[r["opening"] for r in rows],
    )


def trial(word, direction):
    """Keep inactive electric phases and all exchange histories."""
    s = Sector(EDGES, dict(zip(PATH, word, strict=True)), (0,) * 4)
    assert s.layers == ((0,), (1, 2), (3,))
    pos = s.owners.index(PATH[-1] if direction == 0 else PATH[0])
    yes = np.array([w[pos] == 1 for w in s.words])
    v = s.launch()
    rates = [float(yes[0])]
    for n in range(STOP[direction]):
        v *= np.exp(-1j * s.electric)
        for edge in s.layers[n % 3]:
            # Replace the electric-only visit on this edge by the joint one.
            ix = s.swaps[edge]
            z = (s.electric - s.electric[ix]) / 2
            w = np.hypot(z, RATE)
            v = np.exp(-1j * RATE) * (
                (np.cos(w) - 1j * z * np.sin(w) / w) * np.exp(1j * z) * v
                + 1j * RATE * np.sin(w) / w * np.exp(-1j * z) * v[ix]
            )
        rates.append(float(np.sum(abs(v[yes]) ** 2)))
    assert abs(np.vdot(v, v) - 1) < 3e-14
    return rates


def rates(private, shared, direction):
    results = []
    weak = pilot.pilot(0)
    for tag in (1, 2):
        shots = []
        for p, c, g, receiver in product(
            pilot.SLOTS[private], weak, pilot.SLOTS[shared], (1, 2, 3)
        ):
            x, y = (tag, receiver) if direction == 0 else (receiver, tag)
            shots.append(trial((x, p, c, g, y), direction))
        results.append(np.mean(shots, axis=0))
    assert max(abs(results[0][:-1] - results[1][:-1])) < 1e-13
    return np.round(results, 12).tolist()


def read(mounted=False):
    source = sources(mounted)
    pairs = list(product(range(2), repeat=2))
    series = [[rates(i, j, d) for i, j in pairs] for d in range(2)]
    raw = np.vstack([np.asarray(a)[:, :, -1].T for a in series])
    f, b, r, h = raw
    basis = np.vstack([np.ones(4), f - b, r - h])
    v = np.linalg.solve(np.vstack([basis, J]), [0, 0, 0, 1])
    p = 5.0**J / 36
    shifted = p - 0.04 * v
    assert min(shifted) > 0.039
    # These three records precede the first possible tag contrast in their direction.
    early = np.array(
        [np.asarray(series[d])[:, 0, n] for d, n in [(1, 2), (0, 3), (1, 5)]]
    )
    predict = np.vstack([J, raw]) @ np.linalg.inv(np.vstack([np.ones(4), early]))
    mixed = []
    for probs in (p, shifted, np.full(4, 0.25)):
        observed = raw @ probs
        mixed.append(
            dict(
                probabilities=probs.tolist(),
                early=(early @ probs).tolist(),
                rates=observed.tolist(),
                predicted_j_and_rates=(predict @ np.r_[1, early @ probs]).tolist(),
            )
        )
    return dict(
        source=source,
        stops=list(STOP),
        by_direction_opening_tag_count=series,
        invisible_per_unit_j=v.tolist(),
        j_from_gains_and_forward_orthogonal=(
            J @ np.linalg.inv(np.vstack([basis, b]))
        ).tolist(),
        decoder=predict.tolist(),
        mixtures=mixed,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    print(json.dumps(read(parser.parse_args().mounted), indent=2, allow_nan=False))
