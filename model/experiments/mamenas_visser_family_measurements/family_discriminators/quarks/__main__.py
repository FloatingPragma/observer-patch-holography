"""Measure three-colour triality using the two coherent orders of two forward words."""

import argparse
from functools import cache, reduce
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.special import betaincinv

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.quarks import (
    __main__ as quartet,
)
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    determinant,
    pair_modes,
)
from . import compiler as comp

HERE = Path(__file__).resolve().parent
N = 2**23
BOOK = 2**24
SEEDS = (80189, 80207)
BUDGET = 8192
ROOTS = (1 + 0j, comp.OMEGA, comp.OMEGA**2)
RADIUS = float(np.sqrt(2 * np.log(2 * BUDGET / 0.01) / N))
TENSOR = {
    "quark": ("+",),
    "antiquark": ("-",),
    "diquark": ("+", "+"),
    "meson": ("+", "-"),
    "baryon": ("+", "+", "+"),
    "three independent": ("+", "+", "+"),
    "two-quark trace": ("+", "+"),
    "axial colour": ("+",),
    "circular colour": ("+",),
}


def probability(x):
    if not -1e-10 <= x <= 1 + 1e-10:
        raise ValueError(f"Invalid detector probability {x}")
    return min(1.0, max(0.0, round(float(x), 14)))


@cache
def dark_upper(n):
    return 1.0 if n == N else float(betaincinv(n + 1, N - n, 1 - 0.01 / (2 * BUDGET)))


def meter(z, rng, frame):
    raw = z * frame
    totals = [
        int(rng.binomial(N, probability((1 + t) / 2))) for t in (raw.real, raw.imag)
    ]
    decoded = complex(2 * totals[0] / N - 1, 2 * totals[1] / N - 1) * frame.conjugate()
    readings = [
        int(rng.binomial(N, probability((1 - (r.conjugate() * z).real) / 2)))
        for r in ROOTS
    ]
    upper = [dark_upper(v) for v in readings]
    return {
        "starts_per_basis": N,
        "X_Y_positive": totals,
        "mean": [decoded.real, decoded.imag],
        "dark_by_root": readings,
        "dark_upper": [round(v, 10) for v in upper],
        "triality_matches": [(-k) % 3 for k, v in enumerate(upper) if v < 0.002],
    }


def relative(a, b):
    return (a @ b).conj().T @ (b @ a)


def complete(r, rng, frame):
    row = meter(np.trace(r) / 3, rng, frame)
    bound = np.sqrt(12 * np.array([dark_upper(x) for x in row["dark_by_root"]]))
    row["full_colour_frobenius_upper"] = bound.round(8).tolist()
    row["certified_triality"] = [(-i) % 3 for i, v in enumerate(bound) if v < 0.02]
    return row


def sector_plates(pulse, measured, sector, setting):
    _, linear, quad = comp.terms(pulse["port"], setting, sector)
    return tuple(comp.evaluate(measured[key], linear, quad) for key in ("A", "B"))


def booking(pulse, rng):
    measured, raw = {}, {}
    for key, v in pulse["plates"].items():
        target = np.array(v["contrasts"])
        clicks = rng.binomial(BOOK, np.round(target**2 / 4, 14))
        booked = np.minimum(comp.LIMIT, 2 * np.sqrt(clicks / BOOK))
        measured[key] = booked
        raw[key] = {
            "minus_counts": clicks.tolist(),
            "max_shift": round(float(abs(booked - target).max()), 10),
        }
    return measured, raw


def specimens():
    e = np.eye(3, dtype=complex)
    v = np.array([1.0, 1j, 2.0]) / np.sqrt(6)
    return {
        "quark": v,
        "antiquark": v.conj(),
        "diquark": (np.kron(e[0], e[1]) - np.kron(e[1], e[0])) / np.sqrt(2),
        "meson": pair_modes()["trace"],
        "baryon": determinant(),
        "three independent": reduce(np.kron, (v, v, v)),
        "two-quark trace": pair_modes()["trace"],
        "axial colour": e[2],
        "circular colour": (e[0] + 1j * e[1]) / np.sqrt(2),
    }


def compound(plus, minus, rng, frame):
    rows = {}
    reps = {"+": plus, "-": minus}
    for name, vec in specimens().items():
        op = reduce(np.kron, (reps[s] for s in TENSOR[name]))
        rows[name] = meter(np.vdot(vec, op @ vec), rng, frame)
    return rows


def archive_words(rows, rng, frame):
    archived, held = [], []
    for cell, port, sector, edges in quartet.routes(rows):
        slots = [e for e in quartet.law.LABELLING if port in e]
        left = tuple(e for e in slots[::2] if e in edges)
        right = tuple(e for e in slots[1::2] if e in edges)
        exams = {}
        for setting in ("registered", "quadrupole"):
            a, b = [quartet.transport(word, sector, setting) for word in (left, right)]
            exams[setting] = complete(relative(a, b), rng, frame)
        archived.append(
            {
                "cell": cell,
                "port": port,
                "sector": sector,
                "even_fired": left,
                "odd_fired": right,
                "arms": exams,
            }
        )
        if cell != 0:
            donor = quartet.transport(edges, sector, "registered") @ comp.IDENTITY[:, 0]
            held.append((cell, port, sector, donor))
    return archived, held


def direct_colours(a, b, rng):
    bank = []
    for i in range(3):
        counts = []
        for order in (a @ b, b @ a):
            probs = np.maximum(np.round(abs(order[:, i]) ** 2, 14), 0)
            counts.append(rng.multinomial(N, probs / probs.sum()).tolist())
        bank.append(counts)
    return bank


def pulse_study(pulse, applied, held, rng, frame):
    exact = {
        "clock_shift": (comp.CLOCK, comp.SHIFT),
        "commuting": (comp.CLOCK, comp.CLOCK),
    }
    e = np.array([1.0, 0.0, 0.0])
    f = np.array([np.sqrt(3) / 2, 0.5, 0.0])
    exact["real_half_turns"] = tuple(2 * np.outer(v, v) - comp.IDENTITY for v in (e, f))
    arms = {}
    for s in ("registered", "quadrupole"):
        for sec in (0, 1):
            a, b = sector_plates(pulse, applied, sec, s)
            ca, cb = (
                sector_plates(pulse, applied, sec, "conjugate")
                if s == "quadrupole"
                else (a, b)
            )
            arms[f"{s}_{sec}"] = ((a, b), (ca, cb))
    arms.update({s: ((a, b), (a.conj(), b.conj())) for s, (a, b) in exact.items()})
    complete_rows, objects, matrices = {}, {}, {}
    for name, (main, conjugate) in arms.items():
        op, bar = relative(*main), relative(*conjugate)
        if np.max(abs(op.conj() - bar)) > 1e-10:
            raise ArithmeticError(
                "Separate conjugate generator does not reproduce conjugate transport"
            )
        matrices[name] = op
        complete_rows[name] = complete(op, rng, frame)
        objects[name] = compound(op, bar, rng, frame)
    held_rows = []
    for c, p, sector, donor in held:
        exams = {
            s: meter(np.vdot(donor, matrices[f"{s}_{sector}"] @ donor), rng, frame)
            for s in ("registered", "quadrupole")
        }
        held_rows.append({"cell": c, "port": p, "sector": sector, "arms": exams})
    a, b = arms["quadrupole_0"][0]
    alpha, beta = rng.uniform(-np.pi, np.pi, 2)
    specials = {
        "reverse order": complete(relative(b, a), rng, frame),
        "independent plate phase": complete(
            relative(np.exp(1j * alpha) * a, np.exp(1j * beta) * b), rng, frame
        ),
        "unbalanced idle": complete(comp.OMEGA**2 * comp.IDENTITY, rng, frame),
    }
    measured_blank = complex(*specials["unbalanced idle"]["mean"])
    blank_phase = measured_blank / abs(measured_blank)
    specials.update(
        {
            "fitted_blank_phase": [blank_phase.real, blank_phase.imag],
            "unbalanced idle with matched blank correction": complete(
                comp.OMEGA**2 * blank_phase.conjugate() * comp.IDENTITY, rng, frame
            ),
            "dephased order": meter(0j, rng, frame),
            "blank": complete(comp.IDENTITY, rng, frame),
            "single_path_output_counts": direct_colours(a, b, rng),
            "test_plate_phases": [round(alpha, 10), round(beta, 10)],
        }
    )
    return {
        "full_colour": complete_rows,
        "specimens": objects,
        "held": held_rows,
        "controls": specials,
    }


def run():
    pulse = json.loads((HERE / "pulses.json").read_bytes())
    source = json.loads((quartet.archive.HERE / "results.json").read_bytes())[
        "source_excerpt"
    ]
    labs = []
    for seed, frame in zip(SEEDS, (1 + 0j, 1j), strict=True):
        rng = np.random.default_rng(seed)
        measured, raw = booking(pulse, rng)
        archive, held = archive_words(source["rows_hex"], rng, frame)
        study = pulse_study(pulse, measured, held, rng, frame)
        enrollment_rng = np.random.default_rng(seed + 9183)
        for item, (_, _, sector, donor) in zip(study["held"], held, strict=True):
            embedded = np.zeros(6, dtype=complex)
            embedded[3 * sector : 3 * sector + 3] = donor
            p = np.vdot(embedded, quartet.law.SECTORS[0] @ embedded).real
            accepted = int(enrollment_rng.binomial(N, probability(p)))
            item["first_sector_enrollment_pass_refused"] = [accepted, N - accepted]
        labs.append({"seed": seed, "booking": raw, "archive": archive, **study})
    return {
        "schema": "oph.mv.triality.v1",
        "shots": N,
        "booking_shots": BOOK,
        "comparison_budget": BUDGET,
        "signed_radius": RADIUS,
        "centre_order": "1, omega, omega^2; fundamental predicts omega^2",
        "pulse_sha256": sha256((HERE / "pulses.json").read_bytes()).hexdigest(),
        "protocol_sha256": {
            s: sha256((HERE / s).read_bytes()).hexdigest()
            for s in ("PROTOCOL.md", "SPECIMEN_CONTROL.md")
        },
        "source_excerpt": source,
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-archive", type=Path)
    args = parser.parse_args()
    result = run()
    if (
        args.verify_archive
        and quartet.archive.extract(args.verify_archive) != result["source_excerpt"]
    ):
        raise SystemExit("Level-13 source excerpt differs from disk.")
    raw = json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n"
    out = HERE / "results.json"
    if args.check:
        if out.read_text() != raw:
            raise SystemExit("Triality records differ.")
        print("Both triality receivers and all held source records reproduced.")
    else:
        out.write_text(raw)
        print(out)


if __name__ == "__main__":
    main()
