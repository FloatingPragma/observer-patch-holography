"""Compare resolved and inclusive colour charge on a sphere register."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import (
    pair_modes,
)
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import current
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import material

HERE = Path(__file__).resolve().parent
SHOTS, BOOKINGS = 2**33, 2**31
ALPHA = 0.01 / 1024
SEEDS = (664013, 508219)


def interval(hits):
    lo = 0 if hits == 0 else beta.ppf(ALPHA / 2, hits, SHOTS - hits + 1)
    hi = 1 if hits == SHOTS else beta.ppf(1 - ALPHA / 2, hits + 1, SHOTS - hits)
    return np.array([hits / SHOTS, lo, hi])


def ratio(a, b):
    if b[1] <= 0:
        raise ValueError("Fundamental reference unresolved")
    return [
        round(float(a[0] / b[0]), 8),
        float(np.floor(a[1] / b[2] * 1e8) / 1e8),
        float(np.ceil(a[2] / b[1] * 1e8) / 1e8),
    ]


def programs():
    real = current("registered")
    even = current("traceless") - real
    edges = [edge for pair in law.LABELLING for edge in (pair, tuple(reversed(pair)))]

    def power(ds):
        return sum(
            np.linalg.norm(law.seam_terms(ds[a], ds[b])[0][:3, :3]) ** 2
            for a, b in edges
        )

    multiplier = float(np.sqrt(5 * power(real) / (3 * power(even))))
    return {
        name: (
            scale,
            [
                law.seam_terms((real + scale * even)[a], (real + scale * even)[b])
                for a, b in edges
            ],
        )
        for name, scale in (
            ("registered", 0.0),
            ("paper", 1.0),
            ("balanced", multiplier),
        )
    }


def stocks(archive=None):
    raw = sphere.EXCERPT.read_bytes()
    tissue = json.loads(raw)
    if archive and sphere.extract(archive) != tissue:
        raise ValueError("Original sphere differs from the local cell")
    port = sphere.first_word(tissue).index(0)
    rot, fired = material(sphere.steps(tissue), port, 0, np.sqrt(2))
    all_modes = {
        k: rot @ m.reshape(3, 3) @ rot.conj().T
        for k, m in pair_modes().items()
        if k.startswith("g")
    }
    all_modes["mixed"] = (all_modes["g1"] + all_modes["g2"]) / np.sqrt(2)
    all_modes["trace"] = np.eye(3) / np.sqrt(3)
    return (
        rot[:, 0],
        all_modes,
        {
            "level": 13,
            "cell": tissue["cell"],
            "port": port,
            "active_slots": len(fired),
            "archive_sha256": sha256(raw).hexdigest(),
        },
    )


def respond(terms, s, axis, templates):
    ops = np.stack([law.seam_unitary(term, s)[:3, :3] for term in terms])
    unit = np.eye(3)
    # Half the squared arm difference gives 1-Re overlap. Another half is the dark port.
    fundamental = np.mean(np.linalg.norm((ops - unit) @ axis, axis=1) ** 2) / 4
    means = {"fundamental": fundamental}
    for tag, x in templates.items():
        images = ops @ x @ ops.conj().transpose(0, 2, 1)
        means[tag] = np.mean(abs(images - x) ** 2, axis=0).sum() / 4
    return means


def weak_limit(terms, axis, templates):
    gammas = np.stack([term[0][:3, :3] for term in terms])
    norm = np.mean(np.linalg.norm(gammas @ axis, axis=1) ** 2)
    if norm <= 0:
        raise ValueError("Trivial pulse ensemble")
    return {
        name: round(
            float(np.mean(abs(gammas @ x - x @ gammas) ** 2, axis=0).sum() / norm), 9
        )
        for name, x in templates.items()
    }


def measure(archive=None):
    axis, templates, source = stocks(archive)
    ds = programs()
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        lab = {}
        for target in (1 / 8, 1 / 16):
            hits = int(rng.binomial(BOOKINGS, target**2 / 4))
            s = float(np.sqrt(4 * hits / BOOKINGS))
            exposure = {"negative_bookings": hits, "contrast": s, "menus": {}}
            for name, (_, terms) in ds.items():
                probs = respond(terms, s, axis, templates)
                counts = {tag: int(rng.binomial(SHOTS, p)) for tag, p in probs.items()}
                bounds = {tag: interval(n) for tag, n in counts.items()}
                ref = bounds["fundamental"]
                groups = {
                    "all_eight": ["g" + str(i) for i in range(1, 9)],
                    "antisymmetric": ["g2", "g5", "g7"],
                    "symmetric": ["g1", "g3", "g4", "g6", "g8"],
                }
                ratios = {
                    tag: ratio(v, ref)
                    for tag, v in bounds.items()
                    if tag != "fundamental"
                }
                for group, tags in groups.items():
                    ratios[group] = ratio(
                        np.mean([bounds[t] for t in tags], axis=0), ref
                    )
                exposure["menus"][name] = {
                    "dark": counts,
                    "ratios": ratios,
                    "finite_ratios": {
                        t: round(float(v / probs["fundamental"]), 9)
                        for t, v in probs.items()
                        if t != "fundamental"
                    },
                }
            lab[str(target)] = exposure
        labs.append(lab)
    return {
        "source": source,
        "protocol_sha256": sha256((HERE / "PROTOCOL.frozen.txt").read_bytes()).hexdigest(),
        "starts": SHOTS,
        "booking_starts": BOOKINGS,
        "seeds": list(SEEDS),
        "menus": {
            k: {
                "quadrupole_multiplier": m,
                "weak_ratios": weak_limit(terms, axis, templates),
            }
            for k, (m, terms) in ds.items()
        },
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    result = measure(args.archive)
    out = HERE / "results.json"
    if args.check:
        if json.loads(out.read_bytes()) != result:
            raise SystemExit("Colour-factor records differ")
        print("All resolved and inclusive colour-factor banks reproduce.")
    else:
        out.write_text(
            json.dumps(result, sort_keys=True, indent=2, allow_nan=False) + "\n"
        )


if __name__ == "__main__":
    main()
