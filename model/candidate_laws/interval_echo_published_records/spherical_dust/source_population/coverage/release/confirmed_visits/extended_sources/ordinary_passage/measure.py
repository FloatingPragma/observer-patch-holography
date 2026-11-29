"""Acquire native contact, two-contact modular and held free-flight observer records."""

import argparse
import base64
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.experiments.interval_echo_shell_flux.product_address.green_response.material_recoil.overlap_source.native_boundary.stock.aperture import (
    source_reader,
)
from .. import native
from . import contacts, flight

HERE = Path(__file__).resolve().parent
LOCAL = 2**27
PAIR = 2**28
REMOTE = 2**27


def draw(rng, n, prob):
    p = np.array(prob, dtype=float, copy=True)
    assert p.min() > -1e-10 and abs(p.sum() - 1) < 1e-9
    # Fixed sampling grid makes integer output portable across BLAS implementations.
    ticks = np.rint(np.maximum(p, 0) * 2**40).astype(np.int64)
    ticks[np.argmax(ticks)] += 2**40 - ticks.sum()
    return rng.multinomial(n, ticks / 2**40)


def source_flags(rng, n):
    """Follow each ordinary path, native contact and clock to its first stop."""
    car = native.transport.federation(0)
    tables = native.source.clock.native()
    fill = np.repeat(native.FILL, native.SLOTS)
    occupied = rng.integers(8, size=(n, len(fill))) < 8 * fill
    active = np.arange(n)
    position = np.zeros(n, int)
    flags = np.zeros(n, bool)
    appointments = 0
    while len(active):
        appointments += len(active)
        step = rng.integers(4, size=len(active))
        position[active] = (
            position[active] + (step == 0) - (step == 3).astype(int)
        ) % native.LENGTH
        hit = native.raw_reports(car, occupied, 1, tables, rng)
        flags[active[hit]] = True
        keep = ~hit & (position[active] != 0)
        active = active[keep]
        occupied = occupied[keep]
        renew = native.crossing(tables, occupied.size, rng, "single").reshape(
            occupied.shape
        )
        occupied = np.where(
            renew, rng.integers(8, size=occupied.shape) < 8 * fill, occupied
        )
    return flags, appointments


def single_banks(rng, flags, kappa):
    h, _, cross, energy, half = contacts.instruments(kappa)
    result = {}
    for label, paid in (
        ("stopped", int(flags.sum())),
        ("blank", 0),
        ("even", len(flags)),
        ("odd", len(flags)),
        ("sharp", len(flags)),
    ):
        kind = {"stopped": 3, "blank": 0, "even": 1, "odd": 2, "sharp": 3}[label]
        # Re-prepare the saved classical payment instructions; each copy has a fresh write.
        counts = np.array([len(flags) - paid, paid]) * (LOCAL // len(flags))
        local = []
        for probe in (0, 1):
            crossed = 0
            for n, j in zip(counts, (0, kind), strict=True):
                s = cross[j, probe].mean()
                crossed += draw(rng, n, [1 - s, s])[1]
            local.append(int(crossed))
        spectrum = sum(
            draw(rng, n, energy[j]) for n, j in zip(counts, (0, kind), strict=True)
        )
        result[label] = dict(
            starts=LOCAL, crossings=local, energy_clock=spectrum.tolist()
        )

    # A separately retained subset records every launch's confirmed flag and its load arrival.
    # Prepare each paid contact from a sharp native write and sample its actual output column.
    U = expm(-1j * np.pi * h)
    echo = law.echo()
    loads = law.SRC
    trial = []
    for q in (1, 2):
        words = rng.choice([loads.index((1, 0)), loads.index((0, 1))], len(flags))
        heads = np.zeros(len(flags), int)
        for w in np.unique(words):
            ids = np.flatnonzero((words == w) & flags)
            branches = np.flatnonzero(abs(echo[:, w]) > 1e-10)
            assert len(branches) == 2
            heads[ids] = branches[rng.integers(2, size=len(ids))] // 9
        direction = rng.integers(2, size=len(flags))
        passed = np.zeros(len(flags), bool)
        for way, (a, b) in enumerate(((0, q), (q, 0))):
            old = loads.index((a, b))
            new = loads.index((b, a))
            for head in np.unique(heads):
                ids = np.flatnonzero((heads == head) & (direction == way))
                prob = np.sum(abs(U[new::9, 9 * head + old]) ** 2)
                passed[ids] = rng.random(len(ids)) < prob
        trial.append(np.bincount(2 * flags.astype(int) + passed, minlength=4).tolist())
    timer = draw(rng, 2**30, [1 - half, half])
    return dict(calibration_half_swap=timer.tolist(), banks=result, joined=trial)


def pair_sources():
    native_words, raw_hash = native.source.instruments.source_process()
    same = np.array([0.5, 0, 0, 0.5])
    opposite = np.array([0, 0.5, 0.5, 0])
    sources = dict(
        dense=native_words["dense"],
        sparse=native_words["sparse"],
        same=same,
        opposite=opposite,
    )
    for label, p in (("same", same), ("opposite", opposite)):
        for den in (8, 32):
            sources[f"{label}_mix_{den}"] = (1 - 1 / den) * sources["sparse"] + p / den
    return sources, raw_hash


def select_and_read(rng, source, conditional, n):
    # Choose a target with independent ordinary instruments. Each parity of each
    # sharp write has probability one half under its actual native Ramsey herald.
    # Record all three distinct failures (left only, right only, both).
    prob = source @ np.asarray(conditional)
    return draw(rng, n, np.r_[[0.25] * 3, 0.25 * prob]).tolist()


def pairs(rng, sources, kappa):
    _, states, cross, spectral, _ = contacts.instruments(kappa)
    # The independent parked clock reads the native energy modulo 16; its two
    # supported energies on an admitted contact distinguish the two parities.
    reads = {"energy": spectral[1:3, kappa : kappa + 2]}
    for key, index in (("single", 0), ("double", 1)):
        swap = cross[1:3, index].mean(axis=1)
        reads[key] = np.column_stack((1 - swap, swap))
    assert all(abs((abs(c) ** 2).sum() - 1) < 1e-12 for group in states for c in group)
    panels = {}
    for name, p in sources.items():
        cases = {}
        for case, t in reads.items():
            conditional = [np.kron(t[i], t[j]) for i, j in flight.PARITIES]
            cases[case] = select_and_read(rng, p, conditional, PAIR)
        panels[name] = cases
    return panels


def flight_banks(rng, sources, level, kappa):
    info, cal = flight.flight(level, kappa)
    shots = REMOTE
    probes = {}
    for q, models in cal.items():
        datasets = {}
        for name, w in {
            k: sources[k] for k in ("sparse", "dense", "same", "opposite")
        }.items():
            datasets[name] = [
                select_and_read(
                    rng, w, [models[sector][i] for sector in flight.PARITIES], shots
                )
                for i in range(len(flight.TIMES))
            ]
        for j, sector in enumerate(flight.PARITIES):
            datasets["basis_" + str(j)] = [
                select_and_read(
                    rng, np.eye(4)[j], [models[s][i] for s in flight.PARITIES], shots
                )
                for i in range(len(flight.TIMES))
            ]
        datasets["blank"] = [draw(rng, shots, p).tolist() for p in models[None]]
        probes[str(q)] = datasets
    return dict(geometry=info, starts=shots, probes=probes)


def run():
    rng = np.random.default_rng(19182141)
    flags, n = source_flags(rng, 2**14)
    sources, raw_hash = pair_sources()
    reference_path = source_reader.HERE / "source_reader.json"
    reference = json.loads(reference_path.read_bytes())["cases"]
    return dict(
        source=dict(
            starts=len(flags),
            receipts=int(flags.sum()),
            appointments=n,
            flags_little_endian=base64.b64encode(
                np.packbits(flags, bitorder="little")
            ).decode(),
        ),
        ordinary_pair_input_sha256=raw_hash,
        ordinary_one_contact_reference_sha256=sha256(
            reference_path.read_bytes()
        ).hexdigest(),
        one_contact_reference={
            name: reference[name]["records"]["reference"] for name in ("8_A", "8_B")
        },
        calibrations={str(k): single_banks(rng, flags, k) for k in (8, 7)},
        pair_starts=PAIR,
        pair={str(k): pairs(rng, sources, k) for k in (8, 7)},
        times=list(flight.TIMES),
        flight={
            f"{20 * 4**level}/{k}": flight_banks(rng, sources, level, k)
            for level, k in ((0, 8), (1, 8), (0, 7))
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = run()
    path = HERE / "records.json"
    if args.write:
        path.write_text(json.dumps(data, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        assert data == json.loads(path.read_bytes())
    print(
        "Confirmed",
        data["source"]["receipts"],
        "of",
        data["source"]["starts"],
        "source launches;",
        len(data["flight"]),
        "full-board comparisons",
    )
