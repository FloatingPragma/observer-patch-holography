"""Apply two native SWAP clocks to the four archived circular rest preparations and their own hosts."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model.carrier import cell
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from model.experiments.mamenas_visser_family_measurements.rest_mass import __main__ as rest

FILE = Path(__file__).resolve().with_name("same_source.json")
SEEDS = (460133, 460139)
CLOCK_SHOTS = 2**23
RADAR_TRIALS = 2**18
ALPHA = .01 / 512


def sharp(v, sector):
    w = np.zeros(6, dtype=complex)
    w[3*sector:3*sector+3] = v
    return np.outer(w, w.conj())


def bounds(yes, trials):
    lo = 0. if yes == 0 else beta.ppf(ALPHA / 2, yes, trials - yes + 1)
    hi = 1. if yes == trials else beta.isf(ALPHA / 2, yes + 1, trials - yes)
    return np.array([lo, hi])


def ratio(x, y):
    if x is y:
        return [1., 1., 1.]
    if y[1] * y[2] <= 0:
        raise ValueError("The chosen port-one reference response is unresolved")
    limits = [a / b for a in x[1:] for b in y[1:]]
    return [float(x[0] / y[0]), float(min(limits)), float(max(limits))]


def overlap(a, b):
    return max(a[1], b[1]) <= min(a[2], b[2])


def standing(record, ticks, mesh):
    counts = np.array(record["positive_X_Y"])
    z = 2 * counts / rest.SHOTS - 1
    radius = np.hypot(*[max(abs(2 * bounds(k, rest.SHOTS) - 1 - x)) for k, x in zip(counts, z, strict=True)])
    angle = np.arctan2(z[1], z[0])
    err = np.arcsin(radius / np.linalg.norm(z))
    return (np.array([angle, angle-err, angle+err]) * mesh / ticks).tolist()


def two_mark_law(rng, source, probe, edge):
    p = (1 - mv.probability(source, probe)) / 2
    for setting in (np.sqrt(2.), 0., np.sqrt(2.)):
        operators = mv.seam_kraus(edge, setting)
        source, probe = [mv.channel(operators, x) for x in (source, probe)]
        if abs((1 - mv.probability(source, probe)) / 2 - p) > 1e-12:
            raise ValueError("The registered second mark changed its rate")
    # A separate reference ticks at rate 1/2, as in the OW-26 range instrument.
    q = p / (.5 + p)
    total = int(rng.negative_binomial(2 * RADAR_TRIALS, q))
    n = 2 * RADAR_TRIALS
    lo, hi = beta.ppf(ALPHA/2, n, total+1), beta.isf(ALPHA/2, n, total)
    return {"trials": RADAR_TRIALS, "reference_ticks": total, "distance": total/n,
            "distance_interval": [float((1-hi)/hi), float((1-lo)/lo)]}


def compare_source(rng, service, axis, plus, sector, addr, other, lab, mesh, word):
    v = service @ axis
    z = service @ plus
    stocks = {"host": sharp(v, sector), "circular": sharp(z, sector)}
    opposite = sharp([1.,0.,0.], 1-sector)
    meters = {"xy": sharp(np.array([1.,1.,0.])/np.sqrt(2), sector),
              "xz": sharp(np.array([1.,0.,1.])/np.sqrt(2), sector),
              "axial_matched": sharp(axis, sector), "opposite_sector": opposite}
    clocks = {}
    for name, hand in meters.items():
        banks = {}
        for case, source in stocks.items():
            p = (1 - mv.probability(source, hand)) / 2
            # Each pointer and source share a registered turn at the booked seam, so a
            # continuing pure-stock SWAP clock has this same rate on either prior sign.
            for contrast in (0., np.sqrt(2.)):
                operators = mv.seam_kraus((addr, other), contrast)
                s1, h1 = mv.channel(operators, source), mv.channel(operators, hand)
                if abs((1 - mv.probability(s1, h1)) / 2 - p) > 1e-12:
                    raise ValueError("The common native service changed the local SWAP rate")
            hits = int(rng.binomial(CLOCK_SHOTS, np.clip(round(p, 14), 0, 1)))
            banks[case] = {"minus": hits, "interval": bounds(hits, CLOCK_SHOTS).tolist()}
        on, off = banks["circular"], banks["host"]
        effect = [(on["minus"]-off["minus"])/CLOCK_SHOTS, on["interval"][0]-off["interval"][1],
                  on["interval"][1]-off["interval"][0]]
        clocks[name] = {"banks": banks, "excess_minus_rate": effect}
    record = lab["ports"][str(addr)]
    if record["active_edges"] != word:
        raise ValueError("The source uses a different fired service history than the rest measurement")
    radar = {case: two_mark_law(rng, source, opposite, (addr, other)) for case, source in stocks.items()}
    return {"sector": sector, "fired_word": word, "first_opposite_sector_neighbour": other,
            "archived_enrollment_plus_fraction": record["selection"]["enrolled_fraction"],
            "standing_from_archived_counts": standing(record["stationary"], lab["accepted_ticks"], mesh),
            "archived_quadrature_yes": record["stationary"]["positive_X_Y"], "clocks": clocks,
            "opposite_sector_two_mark_radar": radar}


def run():
    old = json.loads((rest.HERE / "results.json").read_text())
    raw = sphere.EXCERPT.read_bytes()
    if hashlib.sha256(raw).hexdigest() != old["source_sha256"]:
        raise ValueError("Different level-13 selected source")
    excerpt = json.loads(raw)
    sectors = sphere.first_word(excerpt)
    tape = sphere.steps(excerpt)
    targets = old["ports"]
    base = cell()
    labs = []
    for i, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        receipts = {}
        for mesh in (1, 64):
            run0 = next(x for x in old["runs"] if x["mesh"] == mesh)["labs"][i]
            contrast = old["bookings"][str(mesh)]["contrast"]
            rows = {}
            for k in targets:
                sec = sectors[k]
                other = next(j for j in base.neighbours[k] if sectors[j] != sec)
                service, fired = rest.material(tape, k, sec, contrast)
                axis, circles, _ = rest.modes(service)
                rows[str(k)] = compare_source(rng, service, axis, circles[:,0], sec, k, other,
                                              run0, mesh, fired)
            anchor = rows[str(targets[0])]
            for row in rows.values():
                mass_ratio = ratio(row["standing_from_archived_counts"], anchor["standing_from_archived_counts"])
                row["rest_energy_ratio"] = mass_ratio
                for name in ("xy", "xz", "axial_matched"):
                    clock = row["clocks"][name]
                    rr = ratio(clock["excess_minus_rate"], anchor["clocks"][name]["excess_minus_rate"])
                    unsigned = [abs(rr[0]), 0. if rr[1] <= 0 <= rr[2] else min(abs(rr[1]),abs(rr[2])),
                                max(abs(rr[1]),abs(rr[2]))]
                    clock["signed_ratio_to_first"] = rr
                    clock["agrees_with_standing_ratio"] = bool(overlap(mass_ratio, rr))
                    clock["absolute_ratio_agrees"] = bool(overlap(mass_ratio, unsigned))
            receipts[str(mesh)] = {"frozen_contrast": contrast, "archived_accepted_ticks": run0["accepted_ticks"],
                                   "ports": rows}
        # In addition to within-mesh comparisons, freeze one calibration at the existing
        # mass study's finest anchor and use the unchanged coefficients at both settings.
        global_anchor = receipts["64"]["ports"][str(targets[0])]
        for panel in receipts.values():
            for row in panel["ports"].values():
                expected = ratio(row["standing_from_archived_counts"], global_anchor["standing_from_archived_counts"])
                row["ratio_to_single_mesh64_rest_reference"] = expected
                for name in ("xy", "xz"):
                    candidate = ratio(row["clocks"][name]["excess_minus_rate"],
                                      global_anchor["clocks"][name]["excess_minus_rate"])
                    row["clocks"][name]["single_mesh64_clock_ratio"] = candidate
                    row["clocks"][name]["single_mesh64_agrees"] = bool(overlap(candidate, expected))
        labs.append({"seed": seed, "meshes": receipts})
    return {"schema": "oph.mv.gravity.same_formed_source.v1", "level": old["level"], "cell": old["cell"],
            "source_file_sha256": old["source_sha256"], "archived_seam_entries": len(tape), "ports": targets,
            "anchor_port": targets[0], "shots_per_new_clock_bank": CLOCK_SHOTS,
            "shots_per_archived_phase_quadrature": rest.SHOTS, "simultaneous_coverage": .99,
            "new_clock_banks": 128, "new_radar_banks": 32, "reused_phase_banks": 32, "max_bounds": 512,
            "interpretation": "Local SWAP comparisons on identically enrolled copies following the source word",
            "labs": labs}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument("--write", action="store_true")
    g.add_argument("--check", action="store_true")
    a = p.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if a.write:
        FILE.write_text(text)
    elif json.loads(text) != json.loads(FILE.read_text()):
        raise SystemExit("Same-source clock receipt differs")
    else:
        print("Same-source clock receipt reproduced")
