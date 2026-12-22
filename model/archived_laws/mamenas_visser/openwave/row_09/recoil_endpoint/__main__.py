"""First-passage-free original-start recoil endpoint calculation and read-only replay."""

import argparse
from functools import cache
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.special import betaincinv, betainccinv

from model.candidate_laws.mamenas_visser import candidate
from ..physical_decay.source import material_momentum
from . import experiment as exp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
SHOTS = 2**22
TAIL = 0.01 / (2 * 4096)
DESIGN = "e0864a782fbdb5dad2619551e199fbfb268376ac5760f24d26709806ffb58c06"
ARMS = (
    "coherent",
    "raw_frame",
    "address_read",
    "incoherent",
    "single_address",
    "energy_pulse",
    "ordinary",
    "cold",
)


@cache
def interval(k, n):
    if not n:
        return [0.0, 1.0]
    return [
        float(betaincinv(k, n - k + 1, TAIL)) if k else 0.0,
        float(betainccinv(k + 1, n - k, TAIL)) if k < n else 1.0,
    ]


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return clean(x.tolist())
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, (float, np.floating)):
        return round(float(x), 12) or 0.0
    return x


def bank(rng, n, winding, arm, angle, ratio, rays):
    signs = np.array(list(product((0, 1), repeat=n)))
    signlaw = np.ones(len(signs)) / len(signs)
    if arm == "cold":
        signlaw = (signs[:, 0] == 0) * 2 / len(signs)
    sign_starts = rng.multinomial(SHOTS, signlaw)
    selection = exp.selection(n, arm)
    coarse = np.zeros_like(selection, int)
    retained = []
    donor_gate = []
    joint = np.zeros((n, n, 4), int)
    marks = exp.level_law(rays, arm)
    sum_probability = 0.0
    for tape, count in zip(signs, sign_starts):
        buckets = rng.multinomial(int(count), selection.ravel()).reshape(2, n)
        coarse += buckets
        kept = int(buckets[1, 0]) if arm != "cold" else 0
        # The initially ground donor already has the terminal g mark. The
        # donor-only multiplicity can therefore fire on a completely blank
        # collector array when no f spectator moved.
        donor_gate.append(int(buckets[0, 0]) if arm == "cold" else kept)
        retained.append(kept)
        if arm in ("ordinary", "cold"):
            continue
        p = exp.recoil(n, tape, exp.wave(n, winding), ratio, angle, arm)
        mask = (np.indices((n, n)).sum(0) - winding) % n == 0
        sum_probability += p[mask].sum() / len(signs)
        q = (p[:, :, None] * marks).ravel()
        joint += rng.multinomial(kept, q / q.sum()).reshape(joint.shape)
    total = joint.sum()
    by_k = joint.sum(axis=0)
    labels = (np.fft.fftfreq(n) * n).round().astype(int)
    sums = np.array(
        [joint[(np.indices((n, n)).sum(0) % n) == j].sum() for j in range(n)]
    )
    bins = {}
    for k in range(n // 2 + 1):
        c = by_k[abs(labels) == k].sum(axis=0)
        m = int(c.sum())
        bins[str(k)] = {
            "counts_by_rung": c,
            "fraction_99": interval(m, int(total)),
            "rung1_error_99": interval(int(m - c[1]), m) if m else None,
        }
    scale = None
    if total and arm == "coherent" and not winding:
        k = n // 2
        # Within the supported three-rung clock (checked by the full-sector join),
        # one wrong rung can change the mean by at most one rung.
        a = bins["0"]["rung1_error_99"][1]
        b = bins[str(k)]["rung1_error_99"][1]
        scale = math.sqrt((1 + b) ** 2 - (1 - a) ** 2) / k
    return {
        "starts_by_sign_word": sign_starts,
        "admitted_by_sign_word": retained,
        "donor_census_by_sign_word": donor_gate,
        "donor_census_with_vacuum_collector": sum(donor_gate) - sum(retained),
        "donor_census_fraction_99": interval(sum(donor_gate), SHOTS),
        "donor_released_by_other_f_donors_displaced": coarse,
        "joint_donor_index_receiver_index_receiver_rung": [*joint],
        "original_launches": SHOTS,
        "admitted": total,
        "admission_99": interval(int(total), SHOTS),
        "cyclic_sum_counts": sums,
        "correct_sum_99": interval(int(sums[winding % n]), int(total))
        if total
        else None,
        "predicted_correct_sum": sum_probability if total else None,
        "receiver_absolute_index": bins,
        "conditional_max_one_index_energy_equivalent_per_rung": scale,
    }


def run():
    assert sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == DESIGN
    rays, levels, _, ratio = exp.native()
    calfile = HERE.parent / "native_energy_transfer/results.json"
    cal = json.loads(calfile.read_bytes())["labs"]
    libs = {}
    rngs = (929503, 929521)
    for lab, (seed, reference) in enumerate(zip(rngs, cal)):
        angle_bounds = reference["gap_calibrations"][0]["positive_gap_interval_99"]
        angle = sum(angle_bounds) / 2
        rng = np.random.default_rng(seed)
        boards = {}
        for n in (5, 8):
            cohort = {}
            for arm in ARMS:
                for wind in (0, 1, -1) if arm == "coherent" else (0,):
                    cohort[f"{arm}/{wind}"] = bank(
                        rng, n, wind, arm, angle, ratio, rays
                    )
            pilots = {}
            for wind in (0, 1, -1):
                spectrum = abs(np.fft.fft(exp.wave(n, wind), norm="ortho")) ** 2
                pilots[str(wind)] = rng.multinomial(SHOTS, spectrum / spectrum.sum())
            boards[str(n)] = {"launch_fourier_counts": pilots, "readouts": cohort}
        # Same emitted material polarization factors from its address on every kept event.
        # In this fresh charge cohort an opposite-sector stock is the unit reference.
        e = rays[:, 1]
        other = exp.references()[0][1][0][:, 1]
        charge = {}
        for tag, ket in (("emitted", e), ("unit", other), ("blank", rays[:, 0])):
            charge[tag] = {}
            for sign in (-1, 1):
                p = material_momentum(np.outer(ket, ket.conj()), 0, sign, 0)
                allocations = (
                    rng.multinomial(SHOTS, [1 / 32, 31 / 32])
                    if tag == "emitted"
                    else [SHOTS, 0]
                )
                charge[tag][str(sign)] = {
                    "no_output": allocations[1],
                    "rotor_bins": rng.multinomial(allocations[0], p),
                }
        libs[str(seed)] = {
            "independent_native_ramsey_seed": reference["seed"],
            "phase_setting": angle,
            "phase_interval_99": angle_bounds,
            "worst_ideal_sum_leakage_from_phase_interval": math.sin(
                (angle_bounds[1] - angle_bounds[0]) / 4
            )
            ** 2,
            "board": boards,
            "five_owner_charge": charge,
        }
    files = [
        Path(candidate.__file__),
        HERE / "DESIGN.md",
        HERE / "experiment.py",
        HERE / "__main__.py",
        calfile,
        HERE.parent / "native_energy_transfer/__main__.py",
        HERE.parent / "physical_decay/source.py",
        HERE.parents[1] / "row_30/native_record/routing.py",
        ROOT / "model/executable_model/carrier.py",
    ]
    return {
        "schema": "oph.mv.recoil-endpoint.v1",
        "parent": "2cc51dde88f51960dc82a6c23d30d1f15ad85aa8",
        "sources": {
            str(p.relative_to(ROOT)): sha256(p.read_bytes()).hexdigest() for p in files
        },
        "native_levels": levels,
        "move_over_spectator_stay": [[x.real, x.imag] for x in ratio],
        "cycles": {str(n): exp.geometry(n) for n in (5, 8)},
        "labs": libs,
        "grade": "Partial",
        "light_mass_established": False,
    }


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    mode = args.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    first = args.parse_args().write
    content = json.dumps(clean(run()), indent=2, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if first:
        path.write_text(content)
    elif path.read_text() != content:
        raise SystemExit("changed recoil receipt")
    else:
        print("Reproduced both two-material recoil endpoints.")
