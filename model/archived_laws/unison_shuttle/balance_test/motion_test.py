"""Independent count and likelihood checks with the compact archived records."""

from collections import defaultdict
from hashlib import sha256
from itertools import combinations
import json
from math import exp, fsum, log

import numpy as np
import pytest

from . import motion
from ..journeys import hand

HERE = motion.HERE


def test_exposure_clock():
    y = np.arange(96).reshape(12, 8) % 7 - 2.0
    tape = {"lo": y - 1, "hi": y + 1}
    slots = np.array([[2, 3, 7], [1, 2, 3]], dtype=int)
    values = motion.exposures(y, slots)
    for row in range(1, len(y)):
        for home, edges in enumerate(slots):
            assert values[row, home] == pytest.approx(
                hand.exposure(tape, edges, row - 1)
            )
        future = y.copy()
        future[row - 1 :] = 100.0
        np.testing.assert_array_equal(motion.exposures(future, slots)[row], values[row])
    np.testing.assert_array_equal(values, motion.exposures(-y, slots))


@pytest.mark.parametrize("movement", [True, False])
def test_likelihood_and_controls(movement):
    F = np.tile([0.0, 0.25, -0.75, 0.625], 200)
    y = np.tile([1.0, 1.0, -1.0, -1.0], 200)
    if not movement:
        y *= 3.0
    result = motion.interval(F, y, movement)

    def ll(beta):
        if movement:
            return fsum(
                log(2 / (1 + exp(-beta * u * z))) for u, z in zip(F, y, strict=True)
            )
        return fsum(
            (z * z - (z - beta * u) ** 2) / 24 for u, z in zip(F, y, strict=True)
        )

    baseline = log(fsum(exp(ll(b)) for b in motion.GRID) / len(motion.GRID))
    assert result["log_e"] == pytest.approx(baseline)
    for b in result["interval"]:
        assert baseline - ll(b) == pytest.approx(log(3600), abs=1e-9)
    reverse = motion.interval(-F, y, movement)
    assert reverse["interval"] == pytest.approx(
        [-b for b in reversed(result["interval"])]
    )
    assert motion.interval(F * 0, y, movement)["interval"] == [None, None]
    strong = motion.interval(F, np.sign(F) * (1 if movement else 4), movement)
    assert strong["log_e"] > motion.CUTOFF and strong["interval"][0] > 0
    if movement:
        assert strong["interval"][1] is None


def test_receipts():
    book = json.loads((HERE / "motion.json").read_bytes())
    assert book["plan"] == sha256((HERE / "MOTION_PLAN.md").read_bytes()).hexdigest()
    assert book["cutoff"] == pytest.approx(log(3600))
    assert set(book["histories"]) == set(motion.SEEDS)
    relays = HERE.parent / "relays"
    pins = json.loads((relays / "receipts.json").read_bytes())["histories"]
    for seed, item in book["histories"].items():
        if seed in pins:
            pin = pins[seed]
            assert item["manifest"] == pin["manifest"]
            assert item["motion"]["both"]["n"] == pin["sources"]
        else:
            held = relays / "held_l3"
            assert (
                item["manifest"]
                == sha256((held / "manifest.json").read_bytes()).hexdigest()
            )
            seals = json.loads((held / "receipts.json").read_bytes())
            assert item["receiver"] in seals[f"shuttle/L3-{seed}/quiet"]
        assert item["receiver"]["receiver"] == 1279
        for key in ("motion", "guide"):
            row = item[key]
            parts = [row["minus"], row["plus"]]
            for stat in ["n", "flat", "information", "score"] + (
                ["moves"] if key == "motion" else []
            ):
                assert row["both"][stat] == pytest.approx(sum(p[stat] for p in parts))
            parts.append(row["both"])
            assert row["common"] == [
                max(x["interval"][0] for x in parts),
                min(x["interval"][1] for x in parts),
            ]
            for panel in parts:
                if key == "guide":
                    s, v = panel["score"], panel["information"]
                    e = log(
                        fsum(exp(b * (s - b * v / 2) / 12) for b in motion.GRID)
                        / len(motion.GRID)
                    )
                    assert panel["log_e"] == pytest.approx(e, abs=1e-12)
                    for beta in panel["interval"]:
                        assert e - beta * (s - beta * v / 2) / 12 == pytest.approx(
                            log(3600), abs=1e-9
                        )


@pytest.mark.parametrize("seed", motion.SEEDS[:-1])
def test_events_from_earlier_independent_extracts(seed):
    # 1240030 has no compact all-home predecessor or all-source extract.
    item = json.loads((HERE / "motion.json").read_bytes())["histories"][seed]
    relays = HERE.parent / "relays"
    journeys = HERE.parent / "journeys"
    shared = defaultdict(list)
    for i, face in enumerate(
        np.load(relays / "faces.npy", allow_pickle=False).tolist()
    ):
        for k in combinations(sorted(face), 2):
            shared[k].append(i)
    edges = np.array([shared[k] for k in sorted(shared)])
    neighbors = [set() for _ in range(1280)]
    for i, j in edges.tolist():
        neighbors[i].add(j)
        neighbors[j].add(i)
    near = []
    for i, adj in enumerate(neighbors):
        near.append(sorted(adj.union(*(neighbors[j] for j in adj)) - {i}))
    with np.load(journeys / f"{seed}.npz", allow_pickle=False) as raw:
        q = raw["charge"]
    t, i = np.nonzero(q[:-1])
    keep = ~q[t[:, None], np.asarray(near)[i]].any(1)
    assert item["guide"]["terminal"] == int((t[keep] == len(q) - 2).sum())
    signs = q[t[keep], i[keep]]
    with np.load(relays / f"{seed}.npz", allow_pickle=False) as raw:
        use = raw["src"] == raw["e"]
        tick = raw["t"][use]
        origin, dest = edges[raw["e"][use]].T
        moved = raw["f"][use] != 0
    assert item["motion"]["terminal"] == int((tick == len(q)).sum())
    charges = q[tick - 2, origin] + q[tick - 2, dest]
    assert (np.abs(charges) == 1).all()
    for name, sign in (("minus", -1), ("plus", 1)):
        assert item["guide"][name]["n"] == int((signs == sign).sum())
        row = item["motion"][name]
        assert row["n"] == int((charges == sign).sum())
        assert row["moves"] == int(moved[charges == sign].sum())
