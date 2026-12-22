"""A native coherent five-link exterior and two distinct angular readouts."""
import argparse
import gzip
import json
import math
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin import __main__ as charged
from model.candidate_laws.mamenas_visser.openwave.row_06.exterior_absorption import instrument
from model.candidate_laws.mamenas_visser.openwave.row_07.whole_exchange.exchange import reference_rotation

HERE = Path(__file__).resolve().parent
WORDS = tuple(product((1, -1), repeat=5))
RING_SHOTS = 2**24
CYCLIC_SHOTS = 2**29
SEEDS = (749061, 749087)
ALPHA = .01
LOOKS = 4096


def align_source():
    tag, survival, original, clocks = charged.source()
    radial, turn, _, rings = instrument.geometry()
    host = radial[0]
    axis = np.real(1j * np.cross(original, original.conj()))
    alignment, _ = Rotation.align_vectors(host[None, :], axis[None, :])
    core = alignment.apply(original.real) + 1j * alignment.apply(original.imag)
    phase = np.vdot(core, turn @ core)
    np.testing.assert_allclose(np.vdot(core, host), 0., atol=1e-12)
    np.testing.assert_allclose(turn @ host, host, atol=1e-12)
    np.testing.assert_allclose(turn @ core, phase * core, atol=1e-12)
    ring = rings[0]
    preps = []
    for i, site in enumerate(ring):
        edges = ((0, site), (site, ring[(i + 1) % 5]))
        for edge in edges:
            for s in (0., math.sqrt(2)):
                registered = law.seam_kraus(edge, s)[0][:3, :3]
                result = reference_rotation(edge, 0, s).T @ registered
                np.testing.assert_allclose(result, np.eye(3), atol=1e-12)
        # Bring the delivered hub into the terminal axial detector and read both SWAP signs.
        incoming = np.outer(core, host)
        for sign in (1, -1):
            delivered = (incoming + sign * incoming.T) / 2
            out = host.conj() @ delivered
            np.testing.assert_allclose(out, sign * core / 2, atol=1e-12)
        preps.append(list(edges))
    return tag, survival, clocks, ring, core, host, phase, alignment, preps


def link(site, sign):
    first = np.eye(5)[:, site]
    return (first + sign * np.roll(first, 1)) / np.sqrt(2)


def shell_bins(vector, rotor):
    wave = vector
    overlaps = []
    for _ in range(10):
        overlaps.append(np.vdot(vector, wave))
        wave = rotor @ wave
    values = instrument.probabilities(np.array(overlaps)[None, :])[0]
    return np.where(values < 1e-13, 0., values)


def cycle_read(signs, which_site):
    chain = np.eye(5)
    for j, sign in enumerate(signs):
        ray = link(j, sign)
        stock = np.outer(ray, ray)
        if which_site:
            stock = np.diag(np.diag(stock))
        chain = chain @ stock
    return float(np.trace(chain))


def angular_bank(rng, survival, site, rotor):
    probabilities = {"source refused": 1 - survival}
    for donation in (1, -1):
        probabilities[f"{donation}/hub retained"] = survival / 4
        for sign in (1, -1):
            bins = shell_bins(link(site, sign), rotor)
            for m, value in enumerate(bins):
                probabilities[f"{donation}/{sign}/{m}"] = survival / 8 * value
    weights = np.array(list(probabilities.values()))
    np.testing.assert_allclose(weights.sum(), 1., atol=1e-12)
    counts = rng.multinomial(RING_SHOTS, weights / weights.sum())
    return dict(zip(probabilities, counts.tolist(), strict=True))


def five_sources(rng, survival):
    # Per ring: missed source, two hub-retained signs, and four delivered donation/link signs.
    events = np.array([1 - survival, *[survival / 4] * 2, *[survival / 8] * 4])
    weights = events
    for _ in range(4):
        weights = np.kron(weights, events)
    counts = rng.multinomial(CYCLIC_SHOTS, weights / weights.sum()).reshape((7,) * 5)
    admitted = {}
    for signs in WORDS:
        choices = [[3, 5] if s == 1 else [4, 6] for s in signs]
        admitted[signs] = int(counts[np.ix_(*choices)].sum())
    return counts, admitted


def run():
    tag, survival, clocks, ring, _, _, phase, alignment, edges = align_source()
    shift = np.roll(np.eye(5), 1, axis=0)
    rotors = {"material": phase * shift, "half_standard": np.exp(-1j * np.pi / 5) * phase * shift}
    bin_laws = {arm: [shell_bins(link(0, s), rotor).round(10).tolist() for s in (1, -1)]
                for arm, rotor in rotors.items()}
    labs, bank = [], {}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        angular, cyclic = {}, {}
        for arm, rotor in rotors.items():
            angular[arm] = [angular_bank(rng, survival, j, rotor) for j in range(5)]
        for instrument_name in ("coherent", "which_site"):
            dephased = instrument_name == "which_site"
            for component in ("X", "Y"):
                key = instrument_name + "/" + component
                counts, cohorts = five_sources(rng, survival)
                bank[f"{seed}/{key}"] = counts.ravel().tolist()
                rows = []
                for signs, n in cohorts.items():
                    mean = cycle_read(signs, dephased) if component == "X" else 0.
                    bright = int(rng.binomial(n, (1 + mean) / 2))
                    value = 2 * bright / n - 1
                    radius = math.sqrt(2 * math.log(2 * LOOKS / ALPHA) / n)
                    rows.append({"signs": signs, "plus_minus": [bright, n - bright], "born": round(mean, 12),
                                 "mean": round(value, 8), "radius": math.ceil(radius * 1e8) / 1e8})
                cyclic[key] = rows
        labs.append({"seed": seed, "angular": angular, "cyclic": cyclic})
    raw = (json.dumps(bank, separators=(",", ":")) + "\n").encode()
    return {"schema": "mv.ow06.coherent_ring.v1", "tag": tag, "source_survival": survival,
            "source_hashes": [charged.ROLE_HASH, charged.CYCLIC_HASH], "source_opportunities": clocks,
            "hub_and_ring_contact_pairs": edges, "outer_ring": ring, "external_alignment_matrix": alignment.as_matrix().round(12).tolist(),
            "one_material_fifth_turn_phase": [round(phase.real, 12), round(phase.imag, 12)],
            "angular_bin_laws_positive_negative_link": bin_laws, "angular_starts": RING_SHOTS,
            "five_source_starts_per_bank": CYCLIC_SHOTS, "raw_source_banks_sha256": sha256(raw).hexdigest(),
            "confidence": 1 - ALPHA, "number_of_estimates_budget": LOOKS, "labs": labs}, raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result, raw = run()
    target, packed = HERE / "results.json", HERE / "source_banks.json.gz"
    data = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if args.write:
        target.write_text(data)
        packed.write_bytes(gzip.compress(raw, mtime=0))
    elif data != target.read_text() or raw != gzip.decompress(packed.read_bytes()):
        raise SystemExit("The coherent field comparison differs")
    print("Reproduced every angular, interference and source outcome in the two simulated stations.")
