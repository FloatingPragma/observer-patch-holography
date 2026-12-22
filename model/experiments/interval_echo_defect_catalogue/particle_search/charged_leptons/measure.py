"""Conjugate spin-drain interference and the complete charged energy range."""

import argparse
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import ceil, comb, floor, inf, nextafter, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.special import betaincinv

from model.candidate_laws.interval_echo.openwave.electron_field.lepton_family.theorem_interfaces.interacting_chain.independent import (
    car,
)
from model.candidate_laws.interval_echo.openwave.electron_field.lepton_family.theorem_interfaces.interacting_chain.independent.measure import (
    spectrum,
)


HERE = Path(__file__).resolve().parent
SOURCE = Path(car.__file__).with_name("records.json")
ANCHOR = SOURCE.parents[3] / "arrival_spin/anchor_spectrum.json"
SHOTS = 2**27


@cache
def signed_map(up, down, kind):
    """Apply transformed creation operators to the image of the Fock vacuum."""
    if kind == "conjugate":
        vacuum = (1 << (2 * car.L)) - 1
        target = (car.L - down, car.L - up)
    else:
        assert kind == "reflect" and up == 4
        vacuum = car.MASK
        target = (up, down)
    words, _ = car.stock(up, down)
    target_words, locate = car.stock(*target)
    entries = []
    for column, word in enumerate(words):
        image, phase = vacuum, 1
        for mode in reversed(range(2 * car.L)):
            if not word & (1 << mode):
                continue
            spin, site = divmod(mode, car.L)
            if kind == "conjugate":
                output = (1 - spin) * car.L + site
                create = False
                factor = (-1) ** (site + spin)
            else:
                output = mode
                create = bool(spin)
                factor = (-1) ** (site * spin)
            image, parity = car.fermion(image, output, create)
            phase *= parity * factor
        entries.append((locate[image], column, phase))
    operator = car.csr(entries, (len(target_words), len(words)))
    assert np.all(abs(operator).sum(axis=1) == 1)
    assert np.all(abs(operator).sum(axis=0) == 1)
    return operator


def verify_maps():
    g = signed_map(4, 4, "conjugate")
    h0 = car.hamiltonian(4, 4)
    assert (g @ h0 != h0 @ g).nnz == 0
    for spin in (0, 1):
        up, down = 5 - spin, 4 + spin
        c = signed_map(up, down, "conjugate")
        ha, hb = car.hamiltonian(up, down), car.hamiltonian(8 - down, 8 - up)
        assert (hb @ c != c @ ha - 16 * c).nnz == 0
        for x in range(8):
            add = car.field(4, 4, x, spin, True)
            hole = car.field(4, 4, x, 1 - spin, False)
            assert (c @ add != (-1) ** (x + spin) * hole @ g).nnz == 0
    h = car.hamiltonian(4, 3)
    j = signed_map(4, 3, "reflect")
    assert (h @ j + j @ h != 3 * 16 * j).nnz == 0
    for up in range(4, 8):
        car.check_symmetries(up, 7 - up)
    # Reversing the sign of hopping in a ring with fixed drain wires.
    for stock in ((4, 4), (5, 4), (4, 3)):
        words = car.stock(*stock)[0]
        phases = [(-1) ** sum((w >> i) & 1 for i in range(1, 16, 2)) for w in words]
        stagger = sparse.diags(phases, dtype=np.int64)
        h = car.hamiltonian(*stock)
        onsite = sparse.diags(h.diagonal(), dtype=np.int64)
        assert (stagger @ h @ stagger != 2 * onsite - h).nnz == 0


def outward(a, b, digits):
    unit = 10**digits
    return [
        floor(nextafter(a, -inf) * unit) / unit,
        ceil(nextafter(b, inf) * unit) / unit,
    ]


def energy_range(source):
    host = source["ground"]["original_energy"]
    minus = next(row for row in source["signed_branches"] if row["sign"] == -1)
    first = minus["complete_dark_and_bright_lines"][0]
    assert first["total_spin"] == "1/2" and first["momenta"] == [2, 6]
    low, high = first["energy"]
    bottom = [low - host[1] + 0.5, high - host[0] + 0.5]
    top = [3 - high - host[1] + 0.5, 3 - low - host[0] + 0.5]
    ratio = outward(top[0] / bottom[1], top[1] / bottom[0], 7)
    assert ratio[1] < 10
    return dict(
        fock_words_per_sign=comb(16, 7),
        spin_projection_block=comb(8, 4) * comb(8, 3),
        corrected_transfer_minimum=outward(*bottom, 9),
        corrected_transfer_maximum=outward(*top, 9),
        maximum_heavy_over_light=ratio,
    )


def empirical_pairs(ceiling):
    comparison = json.loads(ANCHOR.read_bytes(), parse_float=Fraction)["comparison"]
    names = ("electron", "muon", "tau")
    assert comparison["unit"] == "MeV"
    masses = comparison["measured"]
    errors = comparison["reported_uncertainty"]
    reported = {}
    pairs = {}
    for name, mass, error in zip(names, masses, errors, strict=True):
        assert 0 < error < mass
        reported[name] = {"mass": float(mass), "reported_uncertainty": float(error)}
    for i, j in combinations(range(3), 2):
        low = (masses[j] - errors[j]) / (masses[i] + errors[i])
        high = (masses[j] + errors[j]) / (masses[i] - errors[i])
        box = [floor(low * 10**7) / 10**7, ceil(high * 10**7) / 10**7]
        assert box[0] > ceiling
        pairs[f"{names[j]}/{names[i]}"] = box
    return dict(
        source=comparison["pdg"], masses_MeV=reported, reported_mass_ratio_boxes=pairs
    )


def port_rates(source, bank, clock):
    """Fourier recombination of the two local singlet-return drains at 4 and 3."""
    sign = bank["sign"]
    bright = [
        x
        for x in bank["complete_dark_and_bright_lines"]
        if not x["exact_spin_selection_excludes_source"]
    ]
    assert [x["momenta"] for x in bright] == [[2, 6], [1, 7] if sign == 1 else [3, 5]]
    w0, w1 = [pair[0] for pair in bank["whole_gate_two_Bright_momentum_weights"]]
    assert all(
        pair[0] == pair[1] for pair in bank["whole_gate_two_Bright_momentum_weights"]
    )
    pg = source["ground"]["preparation_weight"]
    # At 149 the phase differs from pi by less than 0.00028, using the
    # certified beat-time lower and upper limits with pi < 22/7.
    beat = bank["half_beat_native_time"]
    assert (22 / 7) * max(abs(149 / t - 1) for t in beat) < 0.00028
    phase = 1 if clock == "parked" else -1
    rates = []
    for arm in (1, -1):
        values = []
        for ground, lo, hi in product(pg, w0, w1):
            base = 2 * lo
            upper = (-2 + arm * sign * sqrt(2)) * hi
            assert base + phase * upper > 0
            p = ground * (base + phase * upper) ** 2 / 16
            # Bound the replacement of cos(delta E * 149) by -1.
            error = (
                ground * abs(base * upper) * 0.00028**2 / 16
                if clock == "wait_149"
                else 0
            )
            values.extend((p - error - 1e-15, p + error + 1e-15))
        rates.append(outward(min(values), max(values), 13))
    return rates


def count_bank(rates, stages, rng):
    # Each port is a marginal binomial count. Bonferroni over 12 reported
    # port counts gives at least 99% coverage at the simulated laws.
    p, m = np.mean(rates, axis=1)
    early = [float(np.mean(b)) for b in stages]
    probabilities = [*early, 1 - sum(early) - p - m, p, m]
    counts = [int(n) for n in rng.multinomial(SHOTS, probabilities)]
    assert sum(counts) == SHOTS
    intervals = []
    tail = 0.01 / 24
    for n, bounds in zip(counts[-2:], rates, strict=True):
        systematic = (bounds[1] - bounds[0]) / 2
        a = float(betaincinv(n, SHOTS - n + 1, tail)) if n else 0.0
        b = float(betaincinv(n + 1, SHOTS - n, 1 - tail)) if n < SHOTS else 1.0
        intervals.append(
            outward(max(0.0, a - systematic), min(1.0, b + systematic), 11)
        )
    return dict(
        counts=counts, port_laws_per_start=rates, simultaneous_99_percent=intervals
    )


def verify_free_evolution(source, records):
    """Compare the interferometer with the two actual CAR drains after free flight."""
    ground = spectrum(4, 4, 4).low[0]["vector"]
    words, locate = car.stock(4, 4)
    neel = sum(1 << (site + 8 * (site % 2)) for site in range(8))
    preparation = abs(ground[locate[neel]]) ** 2
    assert len(words) == 4900
    for bank in source["signed_branches"]:
        sign = bank["sign"]
        up, down = (5, 4) if sign == 1 else (4, 3)
        local = [
            car.field(4, 4, x, int(sign < 0), sign > 0) @ ground for x in (0, 4, 3)
        ]
        admitted = np.zeros_like(local[0])
        for k in range(8):
            block = spectrum(up, down, k)
            # Apply the whole binary pass, including the spin-dark levels.
            rank = block.count(bank["upper_window_cut"])
            assert rank <= len(block.low)
            for level in block.low[:rank]:
                vec = level["vector"]
                admitted += vec * np.vdot(vec, local[0])
        evolved = expm_multiply(-149j * car.hamiltonian(up, down) / 16, admitted)
        for key, wave in (("parked", admitted), ("wait_149", evolved)):
            actual = [
                preparation * abs(np.vdot(local[1] + arm * local[2], wave)) ** 2 / 16
                for arm in (1, -1)
            ]
            bounds = (
                records[str(sign)]["parked_coherent_ports_per_start"]
                if key == "parked"
                else records[str(sign)][key]["coherent"]["port_laws_per_start"]
            )
            assert all(
                lo <= p <= hi for p, (lo, hi) in zip(actual, bounds, strict=True)
            )


def run():
    verify_maps()
    source = json.loads(SOURCE.read_bytes())
    rng = np.random.default_rng(849034)
    records = {}
    for bank in source["signed_branches"]:
        sign = bank["sign"]
        rates = port_rates(source, bank, "wait_149")
        assert (rates[0][1] < rates[1][0]) if sign == 1 else (rates[0][0] > rates[1][1])
        mixed = [sum(x) / 2 for x in zip(*rates, strict=True)]
        stages = [
            bank[f"{step}_refusal_per_Neel_start"]
            for step in ("ground", "pump", "window")
        ]
        arms = {
            "coherent": rates,
            "random_arm_phase": [mixed, mixed],
            "reversed_hopping": rates[::-1],
        }
        records[str(sign)] = {
            "parked_coherent_ports_per_start": port_rates(source, bank, "parked"),
            "wait_149": {name: count_bank(p, stages, rng) for name, p in arms.items()},
        }
        c = records[str(sign)]["wait_149"]["coherent"]["simultaneous_99_percent"]
        assert (c[0][1] < c[1][0]) if sign == 1 else (c[0][0] > c[1][1])
    verify_free_evolution(source, records)
    energies = energy_range(source)
    return dict(
        input_sha256={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (
                SOURCE,
                Path(car.__file__),
                SOURCE.with_name("measure.py"),
                ANCHOR,
            )
        },
        energy_range=energies,
        empirical_pairs=empirical_pairs(energies["maximum_heavy_over_light"][1]),
        simulated_original_starts_per_bank=SHOTS,
        count_order=[
            "ground_refusal",
            "pump_refusal",
            "window_refusal",
            "final_refusal",
            "plus_port",
            "minus_port",
        ],
        source_off_ground_return=0,
        sign_banks=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    path = HERE / "results.json"
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_bytes()) == result
        print(
            "Replayed both conjugate spin drains and the complete eight-site charged mass range."
        )
