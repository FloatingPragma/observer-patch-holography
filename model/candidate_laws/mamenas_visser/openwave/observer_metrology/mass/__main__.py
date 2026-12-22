"""Weigh archived Mamenas–Visser material from a momentum-conserving optical reflection."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)
from model.experiments.mamenas_visser_family_measurements.electron_prediction.standard import (
    __main__ as z_standard,
)
from . import optics as op

HERE = Path(__file__).resolve().parent
SEEDS = (613349, 613363)
INCIDENCES = (2**16, 2**17)
PORTS = (1, 2, 4, 10)
ELECTRON_MEV, MUON_MEV, TAU_MEV = 0.51099895069, 105.6583755, 1776.93


def product(triple, other):
    return [triple[0] * other[0], triple[1] * other[1], triple[2] * other[2]]


def read_material(excerpt, contrast, port):
    tape = rest.sphere.steps(excerpt)
    sector = rest.sphere.first_word(excerpt)[port]
    raw, fired = rest.material(tape, port, sector, np.sqrt(2.0))
    service, _ = rest.material(tape, port, sector, contrast)
    host, circle, coin = rest.modes(service)
    admission = float(abs(np.vdot(circle[:, 0], raw @ np.eye(3)[0])) ** 2)
    return coin, admission, np.vdot(host, service @ host), fired


def run_arm(coin, admission, inc, rng, routed=True, offset=0.0, area=1.0):
    result, scans = op.scan(
        coin, inc, admission, rng, routed=routed, offset=offset, area=area
    )
    if result["interaction_detuning_bound"] is None:
        return result, scans
    winner = result["winning_magnitude"]
    out = -int(np.sign(inc)) * winner
    chance = op.reflection(coin, inc, [winner], op.STAGES[-1][0], routed, offset, area)[
        0
    ][0]
    in_ruler = op.wavelength(inc, 1.0, rng)
    out_ruler = op.wavelength(out, admission * chance, rng)
    signals = {
        label: op.frequency(lambda ticks: np.conj(op.optical_step(n, ticks)), frac, rng)
        for label, n, frac in (
            ("incoming", inc, 1.0),
            ("outgoing", out, admission * chance),
        )
    }
    incoming, outgoing = (v["chart_frequency"] for v in signals.values())
    for ruler, energy in ((in_ruler, incoming), (out_ruler, outgoing)):
        expected = abs(ruler["winding"]) * op.FREQUENCY_UNIT
        if not energy[1] <= expected <= energy[2]:
            raise ArithmeticError("Measured vacuum frequency misses its wavelength")
    momentum = abs(in_ruler["winding"] - out_ruler["winding"]) * op.FREQUENCY_UNIT
    de = [
        incoming[0] - outgoing[0],
        incoming[1] - outgoing[2],
        incoming[2] - outgoing[1],
    ]
    result.update(
        {
            "signed_optical_rulers": {"incoming": in_ruler, "outgoing": out_ruler},
            "optical_clocks": signals,
            "recoil_momentum": momentum,
            **op.masses(momentum, de, result["interaction_detuning_bound"]),
        }
    )
    return result, scans


def common(readings):
    lo = max(row[1] for row in readings)
    hi = min(row[2] for row in readings)
    if lo > hi:
        return None
    return [float(np.clip(np.mean([r[0] for r in readings]), lo, hi)), lo, hi]


def source_runs(material, port, rng, scans):
    coin, admission, host, fired = material
    arms = [
        ("moving", direction * n, True, 0.0, 1.0)
        for n in INCIDENCES
        for direction in (1, -1)
    ]
    if port == 4:
        for n in INCIDENCES:
            arms += [("parked", n, False, 0.0, 1.0), ("retarder", n, True, 3 / 16, 1.0)]
        arms += [
            ("half_area", INCIDENCES[0], True, 0.0, 0.5),
            ("cut", INCIDENCES[0], True, 0.0, 0.0),
        ]
    if port == 7:
        arms = [("zero_turn", INCIDENCES[0], True, 0.0, 1.0)]
    records = {}
    for arm, inc, routed, offset, area in arms:
        key = f"{arm}/{inc}"
        records[key], scans[key] = run_arm(
            coin, admission, inc, rng, routed, offset, area
        )
    held = {}
    for label, offset in (
        (("host", 0.0), ("retarder", 3 / 16)) if port == 4 else (("host", 0.0),)
    ):
        relative = host * np.conj(coin[0, 0]) * np.exp(1j * offset / op.MESH)
        held[label] = op.frequency(lambda ticks: relative**ticks, admission, rng)
    return {
        "booked_services": fired,
        "source_admission": admission,
        "optical": records,
        "independent_standing": held,
    }


def run():
    raw = rest.sphere.EXCERPT.read_bytes()
    excerpt = json.loads(raw)
    old = json.loads((rest.HERE / "results.json").read_bytes())
    if (
        hashlib.sha256(raw).hexdigest() != old["source_sha256"]
        or list(PORTS) != old["ports"]
    ):
        raise ValueError("The registered material sources differ")
    contrast = old["bookings"][str(op.MESH)]["contrast"]
    labs, all_scans = [], []
    for seed, clock in zip(SEEDS, old["clock_bits"], strict=True):
        rng = np.random.default_rng(seed)
        rows, spectra = {}, {}
        for port in (*PORTS, old["zero_turn_port"]):
            material = read_material(excerpt, contrast, port)
            scans = {}
            rows[str(port)] = source_runs(material, port, rng, scans)
            spectra[str(port)] = scans
        labs.append(
            {
                "speed_pulses": op.calibrate_speed(rng),
                "offered_clock_opportunities": {
                    str(t): op.clock_stop(clock, op.MESH * t) for t, _ in op.STAGES
                },
                "ports": rows,
            }
        )
        all_scans.append(spectra)
    standard = json.loads((z_standard.HERE / "results.json").read_bytes())
    scale = standard["bridge"]["mesh64"]["common"]["scale_GeV_per_rest_chart_frequency"]
    summary = {}
    for port in PORTS:
        hits = [
            v
            for lab in labs
            for k, v in lab["ports"][str(port)]["optical"].items()
            if k.startswith("moving/")
        ]
        m = common([h["finite_mass"] for h in hits])
        cont = common([h["continuum_mass"] for h in hits])
        standing = common(
            [
                lab["ports"][str(port)]["independent_standing"]["host"][
                    "chart_frequency"
                ]
                for lab in labs
            ]
        )
        summary[str(port)] = {
            "common_finite_mass": m,
            "common_continuum_mass": cont,
            "independent_standing": standing,
            "finite_consistent_with_standing": bool(
                m and standing and max(m[1], standing[1]) <= min(m[2], standing[2])
            ),
            "optical_mass_Z_anchored_GeV_c2": product(m, scale) if m else None,
            "physical_unit_one_sigma_GeV_c2": m[0]
            * scale[0]
            * standard["Z_one_sigma_GeV"]
            / standard["Z_GeV"]
            if m
            else None,
        }
    ranges = [v["common_finite_mass"] for v in summary.values()]
    span = (
        max(z[2] for z in ranges) / min(z[1] for z in ranges) if all(ranges) else None
    )
    raw_scans = json.dumps(
        {
            "columns": [
                "offered_magnitude",
                "source_refusals",
                "transmitted",
                "reflected",
            ],
            "labs": all_scans,
        },
        separators=(",", ":"),
    ).encode()
    report = {
        "schema": "oph.mv.optical-recoil.v1",
        "source_level": 13,
        "source_cell": 0,
        "cell_excerpt_sha256": hashlib.sha256(raw).hexdigest(),
        "mesh": op.MESH,
        "ring_sites": op.SITES,
        "rod_circumference": op.LENGTH,
        "contrast": contrast,
        "rng_seeds": list(SEEDS),
        "starts_per_scan_and_winding_bit": op.SHOTS,
        "starts_per_frequency_quadrature": op.PHASE_SHOTS,
        "simultaneous_counting_coverage": 0.99,
        "look_budget": op.BANK_LIMIT,
        "scan_grid_and_duration": [{"duration": t, "spacing": s} for t, s in op.STAGES],
        "scans_sha256_uncompressed": hashlib.sha256(raw_scans).hexdigest(),
        "source_booking_and_clock_path": "../../../../../experiments/mamenas_visser_family_measurements/rest_mass/results.json",
        "Z_reference_path": "../../../../../experiments/mamenas_visser_family_measurements/electron_prediction/standard/results.json",
        "Z_scale_GeV_per_chart_unit": scale,
        "physical_Z_standard_GeV_and_sigma": [
            standard["Z_GeV"],
            standard["Z_one_sigma_GeV"],
        ],
        "labs": labs,
        "consensus": summary,
        "mass_ratio_upper_any_two_sources": span,
        "PDG_charged_lepton_ratios": {
            "mu/e": MUON_MEV / ELECTRON_MEV,
            "tau/mu": TAU_MEV / MUON_MEV,
        },
    }
    return report, raw_scans


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-archive", type=Path)
    args = parser.parse_args()
    if args.verify_archive and rest.sphere.extract(args.verify_archive) != json.loads(
        rest.sphere.EXCERPT.read_bytes()
    ):
        raise SystemExit("The sphere excerpt differs from the mounted archive")
    data, raw = run()
    output = json.dumps(data, indent=2, allow_nan=False) + "\n"
    receipt = HERE / "results.json"
    banks = HERE / "scans.json.gz"
    if args.check:
        if (
            json.loads(output) != json.loads(receipt.read_bytes())
            or gzip.decompress(banks.read_bytes()) != raw
        ):
            raise SystemExit("Optical recoil replay differs")
        print("Optical recoil scans, individual enrollments and both clocks reproduce.")
    else:
        receipt.write_text(output)
        banks.write_bytes(gzip.compress(raw, mtime=0))


if __name__ == "__main__":
    main()
