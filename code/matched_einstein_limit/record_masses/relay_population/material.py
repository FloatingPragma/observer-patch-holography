"""Prepare returned native words and sample ordinary relay tickets."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.interval_echo_published_records import spherical_dust
from model.experiments.interval_echo_shell_flux.product_address.green_response.material_recoil.overlap_source.native_boundary.stock.aperture import (
    collective_source as source,
)

VOLUME = 960
CHAINS = 8
RELAY_RECORD = Path(source.__file__).with_name("collective_relay_lab.json")
CLOCK_RECORD = Path(spherical_dust.__file__).with_name("reference_comparison.json")


def masks_and_stocks():
    archive = json.loads(RELAY_RECORD.read_bytes())
    tapes = [
        j["source_words"] for j in json.loads(CLOCK_RECORD.read_bytes())["journeys"]
    ]
    assert len(tapes) == CHAINS and all(len(t) == 33 for t in tapes)
    joint = Counter(
        tuple(int(word[0] != word[1]) for word in address)
        for address in zip(*tapes, strict=True)
    )
    sync = {bits: Q(n, 33) for bits, n in joint.items()}
    freq = [sum(v * bits[i] for bits, v in sync.items()) for i in range(CHAINS)]
    separate = {}
    for bits in product((0, 1), repeat=CHAINS):
        weight = Q(1)
        for b, f in zip(bits, freq, strict=True):
            weight *= f if b else 1 - f
        separate[bits] = weight
    original = {(0,) * CHAINS: Q(1)}
    return archive, {
        "unloaded": (original, Q(0)),
        "repaired": ({(1,) * CHAINS: Q(1)}, Q(0)),
        "ordinary_match": (original, Q(archive["equivalent_ordinary_singles"])),
        "same_appointment": (sync, Q(0)),
        "separate_appointments": (separate, Q(0)),
    }


def source_moments(stock):
    mix, ordinary = stock
    assert sum(mix.values()) == 1
    _, _, calibrated = source.records()
    choice = [calibrated["original"], calibrated["source"]]
    base = [Q(0)] * CHAINS
    partial = [Q(0)] * CHAINS
    fractions = [Q(0)] * CHAINS
    for bits, weight in mix.items():
        selected = [choice[b] for b in bits]
        total = ordinary + sum(n for _, _, n, _ in selected)
        for i, (a, b, n, c) in enumerate(selected):
            base[i] += weight * (a + b / 4 + (c + b * (total - n)) / (4 * VOLUME))
            partial[i] += weight * b
            fractions[i] += weight * bits[i]
    return base, partial, fractions


def head_reference():
    _, priors, _ = source.records()
    cells = source.tidal.lab.energy.pair.setup()[2]
    tables = [
        [
            sum(w for c, w in zip(cells, priors[tag], strict=True) if c == j)
            for j in range(4)
        ]
        for tag in ("original", "source")
    ]
    original, repaired = [
        np.array(table, dtype=object).reshape(2, 2) for table in tables
    ]
    assert np.array_equal(
        repaired, np.outer(original.sum(axis=1), original.sum(axis=0))
    )
    return tables


def direct_counts(stock, dose, seed, shots=2**16):
    """Individual source addresses, targets and 32-ticket gate, one emitter per copy."""
    mix, ordinary = stock
    words, priors, _ = source.records()
    masks = np.array(list(mix), dtype=int)
    probs = np.array(list(mix.values()), dtype=float)
    assert int(ordinary) + 1 + dose + 4 * CHAINS < VOLUME
    gate = source.tidal.fastest_relay().reshape(2, 11, 3, 3)
    rng = np.random.default_rng(seed)
    totals = np.zeros(CHAINS, dtype=int)
    accepts = np.zeros(CHAINS, dtype=int)
    for _ in range(shots // 4096):
        n = 4096
        chosen = masks[rng.choice(len(masks), n, p=probs)]
        emit = rng.integers(CHAINS, size=n)
        draws = np.empty((n, CHAINS), dtype=int)
        for bit, kind in enumerate(("original", "source")):
            use = chosen == bit
            draws[use] = rng.choice(
                len(words), use.sum(), p=np.array(priors[kind], float)
            )
        bank = words[draws]
        singles = (bank[:, :, :4] == 1).sum(axis=(1, 2)) + dose + int(ordinary)
        singles += source.fractional_donor(rng, ordinary % 1, n)
        doubles = (bank[:, :, :4] == 2).sum(axis=(1, 2))
        address = rng.integers(VOLUME, size=n)
        target = (address < singles).astype(int) + 2 * (address >= VOLUME - doubles)
        head = bank[np.arange(n), emit, -1].copy()
        open_partial = np.isin(head, source.PARTIAL)
        head[open_partial] = rng.choice(source.PARTIAL, open_partial.sum())
        forward = rng.integers(2, size=n) == 0
        scores = np.where(forward, gate[0, head, 0, target], gate[1, head, target, 0])
        passed = rng.integers(32, size=n) < scores
        totals += np.bincount(emit, minlength=CHAINS)
        accepts += np.bincount(emit[passed], minlength=CHAINS)
    assert totals.sum() == shots
    return dict(
        shots=shots,
        seed=seed,
        passes=accepts.tolist(),
        failures=(totals - accepts).tolist(),
    )
