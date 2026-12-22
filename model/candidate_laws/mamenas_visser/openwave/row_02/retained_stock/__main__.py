"""Reproduce the original source, native comparison paths and finite position counts."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_inertia import (
    __main__ as motion,
)
from model.executable_model import federation
from model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service import (
    __main__ as original,
    detectors as family,
)
from . import instrument

HERE = Path(__file__).resolve().parent
OW = HERE.parents[1]
SHOTS = 2**59
SMALL = 2**24
TAIL = 0.01 / (2 * 4096)
NAMES = ("terminal", "middle")
SEEDS = (712081, 712097)
# Each row acquires a fresh stochastic daughter and both full retained comparisons.
SETTINGS = (
    ("common", False, 1),
    ("common", False, -1),
    ("common", True, 1),
    ("permuted_selector", False, 1),
    ("common_turn", False, 1),
    ("zero_turn", False, 1),
    ("parked", False, 1),
)


def split(rng, n, weights):
    """Thin actual integer denominators. Rare outcomes use their small conditional p."""
    p = np.asarray(weights, float)
    if min(p) < -1e-13 or abs(sum(p) - 1) > 5e-10:
        raise ArithmeticError("An instrument has incomplete outcomes")
    p = np.maximum(p, 0)
    p /= sum(p)
    order = np.argsort(p)
    result = [0] * len(p)
    left = int(n)
    for k, i in enumerate(order[:-1]):
        prob = float(p[i] / math.fsum(p[j] for j in order[k:]))
        hits = int(rng.binomial(left, prob))
        result[i] = hits
        left -= hits
    result[order[-1]] = left
    return result


def interval(k, n):
    return [
        0.0 if k == 0 else float(beta.ppf(TAIL, k, n - k + 1)),
        1.0 if k == n else float(beta.isf(TAIL, k + 1, n - k)),
    ]


def sources():
    archive = json.loads((original.HERE / "results.json").read_bytes())
    origins, clocks, _, tags = motion.inputs()
    order = [*tags, ({0, 1, 2} - set(tags)).pop()]
    rng = np.random.default_rng(archive["seed"])
    booked = {n: family.book(np.sqrt(2) / n, rng) for n in original.MESHES}
    turn = family.gate(booked[64]["contrast"])
    enrolled = {}
    for label, geom in family.sphere_sources(
        json.loads(original.CENSUS.read_bytes())
    ).items():
        amp, _ = family.selector(geom["phase"], rng)
        if label not in ("L13", "independent_charts"):
            continue
        z = family.returns(amp, turn)
        if any(
            abs(z[j] - origins[label][64][role]) > 2e-14
            for j, role in zip(tags, NAMES, strict=True)
        ):
            raise ArithmeticError(
                "The enrolled source differs from the original detector"
            )
        emission = family.bath(z, 64)[192][order[2]]
        old = [
            a["daughter"]["banks"]["192"]["counts"][order[2]]
            for a in archive["runs"][label]["meshes"]["64"]["labs"]
        ]
        enrolled[label] = (amp, z, emission, old)
    return turn, enrolled, order, clocks


def port_counts(rng, n):
    paths = instrument.paths()
    draws = split(rng, n, [p for p, _ in paths.values()])
    all_ports = {
        f"{i:+d},{j:+d},{int(a)},{int(b)}": v
        for (i, j, a, b), v in zip(paths, draws, strict=True)
    }
    return all_ports


def code_readout(m, j, spin):
    """Check the two received qutrits and retain their complete material output."""
    vector = m @ np.kron(np.eye(3)[:, j], spin)
    vector = vector.reshape(3, 3)
    accepted = np.linalg.norm(vector) ** 2
    probabilities = np.sum(abs(vector) ** 2, axis=1) / accepted
    received = vector[j] / np.linalg.norm(vector[j])
    target = abs(np.vdot(spin, received)) ** 2
    if abs(probabilities[j] - 1) > 2e-12 or abs(target - 1) > 2e-12:
        raise ArithmeticError("The identity or polarization changed on arrival")
    return vector.ravel() / math.sqrt(accepted)


def acquire(amp, z, emission, order, service, rails, setting, rng):
    mode, recorded, kick_sign = setting
    mixer = instrument.build(amp, service, mode)
    daughters = split(rng, SHOTS, emission)
    ledgers, estimates = {}, {}
    for j, label in zip(order[:2], NAMES, strict=True):
        ports = port_counts(rng, daughters[6 + j])
        arrived, detected, hits, traces = 0, 0, 0, {}
        for (i, k, a, b), (_, transport) in instrument.paths().items():
            if not a or not b:
                continue
            key = f"{i:+d},{k:+d},1,1"
            count = ports[key]
            received = code_readout(transport, j, rails[:, 0])
            # One sharp source is enrolled at destination coordinate 9. A momentum
            # gradient here multiplies every amplitude by the same unit scalar.
            kicked = received * np.exp(1j * kick_sign * np.pi / 3 * 9)
            flight, refused = instrument.material_flight(
                mixer, rails, kicked, mode == "parked", recorded
            )
            successful = 1 - refused
            categories = list(flight) + ["refused"]
            nums = split(
                rng, count, [v * successful for v in flight.values()] + [refused]
            )
            outcome = dict(zip(categories, nums, strict=True))
            detected += count - outcome["refused"]
            arrived += count
            hits += sum(outcome.get(x, 0) for x in ("0", "held", "+1,-1", "-1,+1"))
            traces[key] = outcome
        prob, limits = hits / detected, interval(hits, detected)
        est = (
            None
            if mode == "parked"
            else [32 * math.asin(math.sqrt(p)) for p in [limits[0], prob, limits[1]]]
        )
        estimates[label] = {
            "address": j,
            "coarrivals": arrived,
            "accepted_four_ticks": detected,
            "back_at_source": hits,
            "frequency_interval": limits,
            "gap_lo_value_hi": est,
        }
        ledgers[label] = {
            "two_signs_two_move_bits": ports,
            "flight_at_both_arrived": traces,
        }
    out = {
        "mode": mode,
        "intermediate_position_read": recorded,
        "sharp_kick_sign": kick_sign,
        "original_upper_starts": SHOTS,
        "daughter_outcomes": daughters,
        "routes": ledgers,
        "readings": estimates,
    }
    e, m = [estimates[k]["gap_lo_value_hi"] for k in NAMES]
    if e is not None and e[0] > 0:
        out["middle_MeV_with_0p511_terminal"] = [
            0.511 * m[0] / e[2],
            0.511 * m[1] / e[1],
            0.511 * m[2] / e[0],
        ]
    return out


def other_detectors(spin, rng, emission, terminal):
    fringes = {}
    for arm in ("sharp_before_comparison", "coherent_between_signs", "sector_record"):
        arms = {}
        for sign in (-1, 1):
            bins = split(
                rng, SMALL, instrument.native_fringe(spin, sign * np.pi / 3, arm)
            )
            k = bins[0] + bins[3]
            arms[str(sign)] = {
                "first_and_second_signs": bins,
                "same": k,
                "same_interval": interval(k, SMALL),
            }
        fringes[arm] = arms
    # This charge read is an externally set link on one arm. Its response can be
    # changed while conserving every sector disposition in the retained comparison.
    charges = {}
    for q in (-1, 0, 1):
        charge = {}
        for sign in (-1, 1):
            theta = sign * q * np.pi / 3
            phase = np.exp(1j * theta)
            xy = []
            for c in (phase.real, phase.imag):
                starts = split(rng, SMALL, emission)
                ports = port_counts(rng, starts[6 + terminal])
                received = sum(n for key, n in ports.items() if key.endswith(",1,1"))
                hits = split(rng, received, [(1 + c) / 2, (1 - c) / 2])
                xy.append(
                    {
                        "upper_starts": SMALL,
                        "daughter_outcomes": starts,
                        "two_signs_two_move_bits": ports,
                        "positive_negative": hits,
                    }
                )
            positive, negative = xy[1]["positive_negative"]
            charge[str(sign)] = {
                "XY": xy,
                "quadrature_Y_plus_interval": interval(positive, positive + negative),
            }
        charges[str(q)] = charge
    native_positions = {}
    for q in (-1, 1):
        outcomes = instrument.native_positions(spin, q * np.pi / 3)
        draw = dict(
            zip(outcomes, split(rng, SMALL, list(outcomes.values())), strict=True)
        )
        home = sum(n for k, n in draw.items() if k.endswith("0"))
        native_positions[str(q)] = {
            "sign_and_endpoint_histories": draw,
            "returned_home": home,
            "home_interval": interval(home, SMALL),
        }
    return {
        "native_fringe": fringes,
        "native_recorded_positions": native_positions,
        "supplied_charge_link_on_arriving_frame": charges,
    }


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run():
    service, data, order, clocks = sources()
    rails = instrument.circular_basis(service)
    for edge in instrument.EDGES:
        if edge not in federation(0).seams:
            raise ArithmeticError("Route does not exist")
    if 5 not in federation(0).neighbours[0] or 9 not in federation(0).neighbours[1]:
        raise ArithmeticError(
            "Source or receiver marks do not occupy neighbouring ports"
        )
    files = [
        HERE / "PROTOCOL.md",
        original.HERE / "results.json",
        original.HERE / "detectors.py",
        original.CENSUS,
        OW / "observer_metrology" / "electron_roles" / "results.json",
        OW / "observer_metrology" / "electron_inertia" / "results.json",
        OW / "stock_transport" / "results.json",
        OW / "row_03" / "clock_handoff" / "results.json",
    ]
    sources_checked = {str(p.relative_to(OW.parents[3])): digest(p) for p in files}
    labs = {}
    for lab, seed, word in zip("AB", SEEDS, clocks, strict=True):
        rng = np.random.default_rng(seed)
        charts = {}
        for label, (amp, z, emission, old) in data.items():
            cohorts = [
                acquire(amp, z, emission, order, service, rails, setting, rng)
                for setting in SETTINGS
            ]
            charts[label] = {
                "archived_upper_daughter_10_bins": old[0 if lab == "A" else 1],
                "cohorts": cohorts,
            }
        labs[lab] = {
            "charts": charts,
            "four_accepted_tick_opportunity": motion.stop(word, 4),
            **other_detectors(
                rails[:, 0], rng, data["independent_charts"][2], order[0]
            ),
        }
    predicted = {
        label: {
            "gap_by_tag": (64 * abs(np.angle(z))).tolist(),
            "middle_MeV": float(
                0.511 * abs(np.angle(z[order[1]]) / np.angle(z[order[0]]))
            ),
            "upper_daughter_probabilities": list(emission),
        }
        for label, (_, z, emission, _) in data.items()
    }
    return {
        "schema": "oph.mv.ow02.localized_stock_return.v1",
        "protocol_and_sources": sources_checked,
        "mesh": 64,
        "address_angular_native_edges": instrument.EDGES,
        "role_order": order,
        "upper_daughter_bin_order": "No pair x3, subthreshold pair x3, resolved pair x3, refusal",
        "smaller_fringe_shots": SMALL,
        "station_seeds": SEEDS,
        "family_error": 0.01,
        "comparison_budget": 4096,
        "inversion_branch": "0 <= g < pi/4",
        "rest_gap_unit": "per chart time, from positive 64*g",
        "cross_pair_sign_order": ["++", "+-", "-+", "--"],
        "predicted": predicted,
        "stations": labs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    result = HERE / "results.json"
    if args.check:
        if result.read_text() != text:
            raise SystemExit("The retained-stock receipt differs")
        print(
            "Reproduced resolved daughters, every retained path, control and four-tick position."
        )
    else:
        result.write_text(text)
