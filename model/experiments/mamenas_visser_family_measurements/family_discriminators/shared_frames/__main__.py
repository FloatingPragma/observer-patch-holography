"""Read material polarizations and paired colour templates in independently oriented labs."""

import argparse
import gzip
from hashlib import sha256
import json
from math import comb
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_defect_catalogue.particle_search import (
    colour_and_nucleons as colour,
)
from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import (
    __main__ as rest,
)
from . import native_reference, orbits

HERE = Path(__file__).resolve().parent
N = 2**24
STARTS = 2**22
CAP = 16384
RADIUS = float(np.sqrt(2 * np.log(2 * CAP / 0.01) / N))
SEEDS = (911703, 911719)
BEACON = np.sqrt([0.1, 0.3, 0.6])
ARMS = ("shared", "independent", "registered")
TAGS = orbits.MODES
FOUR_PORTS = (1, 2, 4, 10)


def counts(rng, starts, probabilities):
    p = np.asarray(probabilities).real.round(13)
    if np.min(p) < -1e-12 or abs(p.sum() - 1) > 1e-10:
        raise ArithmeticError("Detector has an invalid full probability distribution")
    p = np.maximum(p, 0)
    return rng.multinomial(starts, p / p.sum())


def negative_hist(overlap, k, arm):
    """Mixture over relative frames, shared or redrawn among these k copies."""
    if arm == "independent":
        overlap = np.array([np.mean(overlap)])
    p = np.clip((1 - overlap) / 2, 0, 1)
    return np.array(
        [comb(k, n) * np.mean(p**n * (1 - p) ** (k - n)) for n in range(k + 1)]
    )


def parity(hist):
    return float(np.dot(hist, (-1) ** np.arange(len(hist))) / np.sum(hist))


def source_tables(group, lab_service, lab_chart):
    modes = np.stack([colour.pair_modes()[t].reshape(3, 3) for t in TAGS])
    frame = group[lab_chart]
    emitted = frame @ modes @ frame.T
    propagated = lab_service @ emitted @ lab_service.T
    images = (
        group[:, None, :, :]
        @ modes[None, :, :, :]
        @ group[:, None, :, :].transpose(0, 1, 3, 2)
    )
    references = lab_service @ images @ lab_service.T
    overlaps = abs(np.einsum("tij,ruij->tur", propagated.conj(), references)) ** 2
    registered = abs(np.einsum("tij,uij->tu", propagated.conj(), propagated)) ** 2
    marginals = propagated @ propagated.conj().transpose(0, 2, 1)
    rays = {
        kind: lab_service @ frame @ r
        for kind, r in (("attached", BEACON), ("cycled", np.roll(BEACON, -1)))
    }
    weights = {
        kind: np.einsum("i,tij,j->t", ray.conj(), marginals, ray).real
        for kind, ray in rays.items()
    }
    free = np.einsum("rij,j->ri", group, BEACON) @ lab_service.T
    weights["independent"] = np.einsum(
        "ri,tij,rj->tr", free.conj(), marginals, free
    ).real.mean(axis=1)
    return overlaps, registered, weights


def orbit_bank(rng, overlaps, registered, i, arm):
    bank = []
    for j in range(len(TAGS)):
        o = np.array([registered[i, j]]) if arm == "registered" else overlaps[i, j]
        bank.append(
            [counts(rng, N, negative_hist(o, k, arm)).tolist() for k in range(1, 5)]
        )
    return bank


def signatures(bank):
    return np.array([[parity(h) for h in row] for row in bank])


def beacon_bank(rng, overlaps, weights, i):
    bank = []
    positive = (1 + weights[i]) / 2
    for j in range(len(TAGS)):
        pair = negative_hist(overlaps[i, j], 3, "shared")
        joint = np.outer(pair, [positive, 1 - positive])
        bank.append(counts(rng, N, joint.ravel()).reshape(4, 2).tolist())
    return bank


def beacon_signature(bank):
    b = np.asarray(bank)
    pair = [parity(v) for v in b.sum(axis=2)]
    # Each row is a fresh, equally sized bank on the same anonymous source.
    beam = np.mean((b[:, :, 0].sum(axis=1) - b[:, :, 1].sum(axis=1)) / N)
    return np.array([*pair, beam])


def compatible(observed, standards):
    return [
        name
        for name, fit in standards.items()
        if np.max(abs(observed - fit)) <= 2 * RADIUS
    ]


def blinded(rng, service, group):
    chart = int(rng.integers(len(group)))
    overlaps, registered, weights = source_tables(group, service, chart)
    order = rng.permutation(len(TAGS))
    key = {f"L{n + 1:02}": int(i) for n, i in enumerate(order)}
    result = {}
    for arm in ARMS:
        standards = {
            tag: orbit_bank(rng, overlaps, registered, i, arm)
            for i, tag in enumerate(TAGS)
        }
        fits = {tag: signatures(v) for tag, v in standards.items()}
        held = {}
        for lot, i in key.items():
            bank = orbit_bank(rng, overlaps, registered, i, arm)
            values = signatures(bank)
            held[lot] = {
                "histograms": bank,
                "compatible_by_depth": [
                    compatible(values[:, :k], {t: v[:, :k] for t, v in fits.items()})
                    for k in range(1, 5)
                ],
            }
        result[arm] = {"standards": standards, "held": held}
    beacon = {
        tag: beacon_bank(rng, overlaps, weights["attached"], i)
        for i, tag in enumerate(TAGS)
    }
    fits = {tag: beacon_signature(h) for tag, h in beacon.items()}
    controls = {}
    for kind, weight in weights.items():
        held = {}
        for lot, i in key.items():
            bank = beacon_bank(rng, overlaps, weight, i)
            observed = beacon_signature(bank)
            held[lot] = {
                "counts": bank,
                "ray_mean": float(observed[-1]),
                "compatible": compatible(observed, fits),
                "pairs_only": compatible(
                    observed[:-1], {t: v[:-1] for t, v in fits.items()}
                ),
            }
        controls[kind] = held
    return {
        "source_key": {s: TAGS[i] for s, i in key.items()},
        "orbit": result,
        "beacon_standards": beacon,
        "beacon_held": controls,
    }


def singlet_read(
    rng, raw_pair, first, second, group, calibration_chart, weight, scrambled=False
):
    if scrambled:
        pool = np.array([np.kron(raw_pair[0], g @ raw_pair[1]) for g in group])
    else:
        pool = np.array([np.kron(*raw_pair)])
    rho = np.einsum("ni,nj->ij", pool, pool.conj()) / len(pool)
    analyzer = group[calibration_chart]
    joint = []
    for x in colour.AXES:
        for y in colour.AXES:
            basis = np.kron(analyzer @ x, analyzer @ y)
            p = np.diag(basis.conj().T @ rho @ basis).real
            joint.append(
                counts(
                    rng,
                    STARTS,
                    [1 - first, first * (1 - second), *(first * second * p)],
                )
            )
    h = np.array(joint)
    used = h[:, 2:].sum(axis=1)
    if np.any(used == 0):
        return {"counts": h.tolist(), "mean_interval": None}
    rate = np.sum(weight * (h[:, 2:] / used[:, None]))
    half = np.sqrt(
        np.log(2 * 512 / 0.01) * np.sum(np.ptp(weight, axis=1) ** 2 / used) / 2
    )
    return {
        "counts": h.tolist(),
        "mean_interval": [round(float(v), 8) for v in (rate, rate - half, rate + half)],
    }


def polarizations(rng, tape, sectors, group):
    tasks = {
        "axis_axis": (0, 0),
        "plus_plus": (1, 1),
        "minus_minus": (2, 2),
        "plus_minus": (1, 2),
        "axis_plus": (0, 1),
        "mixed_frames_plus_minus": (1, 2),
    }
    out = {}
    weight = colour.pair_weights()["trace"]
    lab_chart = int(rng.integers(len(group)))
    for port in FOUR_PORTS:
        service, active = rest.material(tape, port, sectors[port], np.sqrt(2))
        axis, circular, _ = rest.modes(service)
        modes = np.column_stack([axis, circular])
        stock = service @ np.eye(3)[0]
        enrolled = abs(modes.conj().T @ stock) ** 2
        delivered = service @ modes
        bank = {
            name: singlet_read(
                rng,
                [delivered[:, i], delivered[:, j]],
                enrolled[i],
                enrolled[j],
                group,
                lab_chart,
                weight,
                scrambled=name.startswith("mixed_frames"),
            )
            for name, (i, j) in tasks.items()
        }
        out[str(port)] = {"sector": sectors[port], "active": active, "banks": bank}
    return out


def run():
    source = json.loads(sphere.EXCERPT.read_bytes())
    sectors, tape = sphere.first_word(source), sphere.steps(source)
    exact, group = orbits.oriented_group()
    _, group_second = orbits.oriented_group(1)
    grams = orbits.grams(exact)
    active = [
        p
        for p, s in enumerate(sectors)
        if s == 0 and any(p in (a, b) and sign < 0 for a, b, _, sign in tape)
    ]
    labs = []
    for seed, p in zip(SEEDS, active[:2], strict=True):
        rng = np.random.default_rng(seed)
        service, word = rest.material(tape, p, sectors[p], np.sqrt(2))
        bank = blinded(rng, service, group)
        bank.update(
            seed=seed,
            port=p,
            active=word,
            polarizations=polarizations(rng, tape, sectors, group_second),
        )
        other, _ = rest.material(tape, p, 1, np.sqrt(2))
        wrong = np.r_[np.zeros(3), other @ np.eye(3)[0]]
        pass_probability = np.vdot(wrong, law.SECTORS[0] @ wrong).real
        accepted, refused = counts(rng, N, [pass_probability, 1 - pass_probability])
        bank["wrong_sector_control"] = {
            "starts": N,
            "refused": int(refused),
            "sector_accepted": int(accepted),
        }
        labs.append(bank)
    return {
        "schema": "oph.mv.relational-frames.v1",
        "source_sha256": sha256(sphere.EXCERPT.read_bytes()).hexdigest(),
        "seeds": list(SEEDS),
        "shots": N,
        "trace_starts": STARTS,
        "signed_radius": RADIUS,
        "moments_as_rationals": [[[str(q) for q in row] for row in m] for m in grams],
        "exact_orbit_classes_by_depth": [orbits.classes(m) for m in grams],
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    result = run()
    _, group = orbits.oriented_group()
    held = native_reference.execute(group, negative_hist)
    result["native_reference"] = {k: v for k, v in held.items() if k != "records"}
    banks = json.dumps(held, separators=(",", ":")).encode()
    result["native_reference"]["full_banks_sha256"] = sha256(banks).hexdigest()
    sphere_path = HERE / "native_reference.json.gz"
    path = HERE / "results.json"
    if args.check:
        if (
            json.loads(path.read_bytes()) != result
            or gzip.decompress(sphere_path.read_bytes()) != banks
        ):
            raise SystemExit("Shared-frame records differ.")
        print(
            "Two stations reproduced the orbit, reference-ray and material coincidence banks."
        )
    else:
        sphere_path.write_bytes(gzip.compress(banks, mtime=0))
        path.write_text(json.dumps(result, indent=1) + "\n")
        print(path)


if __name__ == "__main__":
    main()
