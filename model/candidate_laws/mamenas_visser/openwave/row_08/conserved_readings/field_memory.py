"""Read a commissioned two-stock field memory addressed by the cold pair."""

import argparse
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...row_22.flux_work import contacts
from ..particle_hole.__main__ import SOURCE, branches, references


ARCHIVE = Path(contacts.__file__).with_name("RECORDS.json")
SEEDS = (828211, 828223)
STARTS = 2**40
TOL = 3e-12
METER_BINS = ("first self refusal", "first plus", "second self refusal",
              "minus then plus", "auxiliary refusal", "work pointer return")
FIELD_BINS = ("code even", "code odd", "outside even", "outside odd")
COLLISION_BINS = ("plus 01", "plus 10", "minus 01", "minus 10")


def commissioning(station, archived):
    """Recover the actual material axes and the two independently calibrated pointer laws."""
    rng = np.random.default_rng(station)
    writer, frame, code = contacts.writer(rng)
    meter = contacts.energy_meter(rng, frame)["odd_read"]["even_odd_bins"]
    record = archived["stations"][str(station)]
    if writer["charged_runs"][0]["minus"] != record["writer"]["charged_runs"][0]["minus"]:
        raise ValueError("the archived workbench setting changed")
    for model, original in zip(meter, record["meter"]["odd_read"]["even_odd_bins"], strict=True):
        np.testing.assert_allclose(model["theory"], original["theory"], atol=6e-12, rtol=0)
        if model["original"] != original["original"]:
            raise ValueError("the independent work-pointer counts changed")
    resident = np.zeros((6, 6), complex)
    resident[:3, :3] = frame[:, :2] @ frame[:, :2].conj().T / 2
    return resident, code, np.array([b["theory"] for b in meter])


def compare_ground(ray, resident, rng):
    """Post one setting on independent AA, BB and AB stocks and freeze it for every visit."""
    visitor = np.outer(ray, ray.conj())
    overlap = np.vdot(ray, resident @ ray).real
    negative = [0., (1 - np.trace(resident @ resident).real) / 2, (1 - overlap) / 2]
    setting, records = contacts.posting(rng, negative)
    return {"ideal_contrast": float(np.linalg.norm(visitor - resident)),
            "minus_probabilities": list(map(float, negative)),
            "pilot_minus": records[0]["minus"], "posted_contrast": setting}


def fixed_posting_residual(setting):
    """Pull back a basis of rail effects through the actual visitor–rail product service."""
    ks = law.seam_kraus(contacts.EDGE, setting)
    rail = sum(ks)[:3, :3]
    pair = [np.kron(k, rail) for k in ks]
    residual = 0.
    for effect in np.eye(9).reshape(9, 3, 3):
        probe = np.kron(np.eye(6), effect)
        pulled = sum(k.conj().T @ probe @ k for k in pair)
        expected = np.kron(np.eye(6), rail.conj().T @ effect @ rail)
        residual = max(residual, float(np.max(abs(pulled - expected))))
    if residual > TOL:
        raise ArithmeticError("the rail responds to the visitor at a fixed ordinary setting")
    return residual


def field_read(code, rotations):
    """Read both commuting code and parity outcomes, retaining each outside outcome."""
    final = np.kron(*rotations) @ code[:, 0]
    weights = []
    outside = []
    for i, sign in enumerate((1, -1)):
        component = (final + sign * contacts.SW @ final) / 2
        amplitude = np.vdot(code[:, i], component)
        weights.append(abs(amplitude)**2)
        outside.append(np.linalg.norm(component - amplitude * code[:, i])**2)
    probabilities = np.array(weights + outside)
    np.testing.assert_allclose(probabilities.sum(), 1, atol=TOL, rtol=0)
    return probabilities


def source_read(visitors, instrument):
    """Read the actual subsequent comparison sign and both sharp sectors."""
    source = np.kron(*visitors)
    results = []
    for ks in instrument:
        grid = sum(abs(k @ source)**2 for k in ks).reshape(2, 3, 2, 3)
        sector = grid.sum(axis=(1, 3))
        np.testing.assert_allclose(np.diag(sector), 0, atol=TOL, rtol=0)
        results.extend([sector[0, 1], sector[1, 0]])
    np.testing.assert_allclose(sum(results), 1, atol=TOL, rtol=0)
    return np.array(results)


def parked_field_check(instrument):
    """Source effects for all fates, including loss of either addressed order in routing."""
    ident = np.eye(36)
    completion = sum(k.conj().T @ k for ks in instrument for k in ks)
    np.testing.assert_allclose(completion, ident, rtol=0, atol=TOL)
    # A sorting route can drop every marked-clear pair. Keeping that failure
    # restores the identical summed source effect on arbitrary field correlations.
    accepted = np.kron(law.SECTORS[0], law.SECTORS[1])
    failed = ident - accepted
    np.testing.assert_allclose(accepted @ completion @ accepted + failed, ident, rtol=0, atol=TOL)
    return {"lossless_source_effect_error": float(np.max(abs(completion - ident))),
            "sorting_route_accepted_rank": int(np.trace(accepted)),
            "sorting_route_failure_rank": int(np.trace(failed))}


def bank(field, source, pointer, rng):
    """All tracial starts on the staged bench, with ideal reseating between operations."""
    # Each independently offered ordered ground pair is one of 36 equally likely
    # tracial level pairs. The native even projection of two orthogonal rails accepts half.
    enrollment = 1 / (36 * 36 * 2)
    refusal = np.array([35/36, 35/1296, 1/2592])
    # Inside the code the nondemolition census prepares its calibrated E or O
    # ray. No pointer calibration is ascribed to the other two material outcomes.
    terminal = np.concatenate((field[0] * pointer[0], field[1] * pointer[1], field[2:]))
    complete = np.concatenate((refusal, (enrollment * np.outer(source, terminal)).ravel()))
    np.testing.assert_allclose(complete.sum(), 1, atol=TOL, rtol=0)
    if np.min(complete) < 0:
        raise ArithmeticError("negative terminal probability")
    # Keep rare split bins at double precision. Put the harmless unit-sum
    # roundoff in the large initial refusal before passing the law to the sampler.
    p = complete.copy()
    p[0] += 1 - math.fsum(p)
    counts = rng.multinomial(STARTS, np.roll(p, -1))
    counts = np.roll(counts, 1)
    return {"source_sign_and_word_given_enrollment": source.tolist(),
            "initial_refusals": counts[:3].tolist(),
            "original_start_counts": counts[3:].reshape((len(source), 14)).tolist(),
            "terminal_given_enrollment": terminal.tolist()}


def offers(sectors, settings):
    a, b = [settings[i] for i in sectors]
    return {"separate ends": (a, b), "left only": (a, 0.), "right only": (0., b),
            "parked": (0., 0.), "common marked setting": (settings[1], settings[1]),
            "replayed left posting": (settings[1], 0.)}


def run():
    archived = json.loads(ARCHIVE.read_bytes())
    modes, _, _ = references()
    cold = [m[:, 0] for m in modes]
    instrument = branches(SOURCE)
    labs = {}
    summary = {}
    for station, seed in zip(contacts.LABS, SEEDS, strict=True):
        resident, code, pointer = commissioning(station, archived)
        rng = np.random.default_rng(seed)
        pilots = [compare_ground(ray, resident, rng) for ray in cold]
        settings = [p["posted_contrast"] for p in pilots]
        residual = max(fixed_posting_residual(s) for s in settings)
        cases = {}
        headline = {}
        for visits in (3, 6):
            for name, sectors in (("ordered hosts", (0, 1)), ("reversed stocks", (1, 0))):
                for arm, pair in offers(sectors, settings).items():
                    # The stock and resident share their booked native turn.
                    # Mismatched and moving orbital densities are transported
                    # together throughout every block of fixed-setting visits.
                    turns = [np.linalg.matrix_power(sum(law.seam_kraus(contacts.EDGE, s)), visits)
                             for s in pair]
                    visitors = [turn @ cold[b] for turn, b in zip(turns, sectors, strict=True)]
                    field = field_read(code, [turn[:3, :3] for turn in turns])
                    after = source_read(visitors, instrument)
                    bypass = np.array([1., 0.] if sectors == (0, 1) else [0., 1.])
                    label = f"{visits}/{name}/{arm}"
                    cases[label] = {"field_code_and_parity": field.tolist(),
                                    "collision": bank(field, after, pointer, rng),
                                    "collision bypass": bank(field, bypass, pointer, rng)}
                    headline[label] = {"sharp_odd": float(field[1] + field[3]),
                                       "coded_odd": float(field[1]),
                                       "outside_code": float(field[2] + field[3])}
        labs[str(station)] = {"seed": seed, "ground_postings": pilots,
                              "fixed_posting_effect_residual": residual,
                              "code_pointer_laws": pointer.tolist(), "offers": cases}
        summary[str(station)] = headline
    return {"source": "source-clock cold rays on fixed hosts 01, with initial stock order 01 or 10",
            "workbench": list(contacts.EDGE), "source_collision": list(SOURCE),
            "model": "staged bench on fresh preparations with supplied lossless loading and return",
            "delivery": "Two sequential rail/visitor turns use the (2,3) bench. The memory is parked and the visitors are reseated at (0,1) by the identity on their orbital coordinates. This is a supplied map without a measured routing success rate.",
            "field_instrument": "Sharp SWAP parity is native. The code-qualified pointer model first supplies an ideal code/parity projection and reserves two bins for material outside the calibrated code.",
            "initial_link": "native positive exchange on two orthogonal commissioned triplet rays",
            "fixed_posting_control": "replayed left posting applies the identical g1-calibrated turn to either stock ordering",
            "timing": "three or six visits on the row-22 bench, followed by the row-8 collision or direct read",
            "field_order": FIELD_BINS, "pointer_order_per_code": METER_BINS,
            "terminal_order": [f"{code}: {k}" for code in FIELD_BINS[:2] for k in METER_BINS]
                              + list(FIELD_BINS[2:]),
            "initial_refusal_order": ["host", "source", "initial even link"],
            "collision_order": COLLISION_BINS, "bypass_order": ["untouched 01", "untouched 10"],
            "originals_per_arm": STARTS, "pilot_originals_per_comparison": contacts.PILOTS,
            "enrolled_fraction": 1 / 2592, "parked_field_check": parked_field_check(instrument),
            "stations": labs, "summary": summary}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="include all initial refusals and terminal bins")
    args = parser.parse_args()
    result = run()
    print(json.dumps(result if args.full else result["summary"], indent=2, allow_nan=False))
