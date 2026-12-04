"""Transport a signed excess to the rank-49 contact and read the energy on the far seam."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
import json
from math import isqrt, pi, sin, sqrt
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.linalg import expm

from model.experiments.joined_seam.replay import DOUBLE, KAPPA, LOADS, VACANT, WEAK_DOWN, WEAK_UP

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ..receipts import matches
from ..row_04.phase_domain import APERTURE_SHA256
from . import radiative_readout as radiation


HERE = Path(__file__).resolve().parent
LEAD = (1557806151, 1557806149, 1557806194)
FAST_PERIOD = 4 * pi / sqrt(297)
CYCLES = 74
FAR_GATE = CYCLES * FAST_PERIOD


def require(condition, message):
    if not condition:
        raise ValueError(message)


def register(chart):
    raw = (HERE.parent / "row_04/phase-aperture.json").read_bytes()
    require(sha256(raw).hexdigest() == APERTURE_SHA256, "The enrolled lead camera changed")
    camera = json.loads(raw)
    gates = {tuple(g[:2]): g[2] for g in camera["gateways"] if g[2] is not None}
    require(camera["manifest_sha256"] == json.loads(radiation.WIRING.read_bytes())["manifestSHA256"]
            and LEAD[0] == chart.source[1] and set(LEAD[1:]).isdisjoint(chart.sites),
            "The lead is not an extension of the rank-49 aperture")
    # From the contact mouth, use the lowest unused enrolled neighbor outside the face chart.
    selected = [LEAD[0]]
    for _ in LEAD[1:]:
        neighbors = {p for e in gates if selected[-1] in e for p in e} - set(chart.sites) - set(selected)
        selected.append(min(neighbors))
    require(tuple(selected) == LEAD, "A different lead was selected")
    links = tuple(zip(LEAD, LEAD[1:]))
    return links, [gates[tuple(sorted(e))] for e in links]


@dataclass
class Word:
    stocks: dict
    pointer: dict

    def exchange(self, a, b):
        edge = tuple(sorted((a, b)))
        sign = 1 if a < b else -1
        term = swap_term(self.stocks[a], self.stocks[b], sign * self.pointer[edge])
        require(term.amplitude == 1 and term.collar is None, "A material flight step writes an extra record")
        return Word(self.stocks | {a: term.left, b: term.right}, self.pointer | {edge: sign * term.flux})


def lead_sector(mouth_word, links):
    """Resolve the signed exchange on one distinguishable stock in the upper-stock guide."""
    words = [mouth_word]
    for edge in links:
        words.append(words[-1].exchange(*edge))
    twice_h = sp.zeros(len(words))
    for i, word in enumerate(words):
        for a, b in links:
            target = word.exchange(a, b)
            j = words.index(target)
            twice_h[i, i] += 2 * KAPPA * (LOADS[word.stocks[a]] - LOADS[word.stocks[b]])**2 + 1
            twice_h[j, i] -= 1
    return words, twice_h


def apparatus():
    chart = radiation.load_chart()
    require(len(LEAD) == 3 and tuple(sorted(chart.source)) == chart.source,
            "The detector requires a three-site lead and the recorded signed contact")
    links, ranks = register(chart)
    edges = (*chart.edges, *(tuple(sorted(edge)) for edge in links))
    initial = chart.initial | dict.fromkeys(LEAD[1:], WEAK_UP)
    before = dict(zip(chart.edges, chart.gradient, strict=True))
    words, twice_h = lead_sector(Word(initial, before | dict.fromkeys(edges[-len(links):], 0)), links)
    for i, word in enumerate(words):
        field = ElectricField(edges, word.pointer, faces=chart.faces)
        require(field.divergence() == {p: CHARGE_THIRDS[s] for p, s in word.stocks.items()},
                "Unbalanced separated source")
        field.step(Fraction(radiation.H))
        require(all(field.read(*edge) == word.pointer[edge] for edge in edges),
                "The moving input already excites a propagating field")
        require(word.stocks[LEAD[i]] == DOUBLE and word.stocks[chart.source[0]] == VACANT,
                "Wrong separated signed excesses")

    require(twice_h == sp.Matrix([[17, -1, 0], [-1, 34, -1], [0, -1, 17]]),
            "The signed exchange does not implement the three-position guide")
    require((twice_h - 16 * sp.eye(3)).is_positive_definite,
            "An incoming component fails the eight-unit material threshold")
    return chart, ranks, words, twice_h


def outcomes(chart, words):
    """Joint ordinary service, then read the undisturbed far seam seven times on each limb."""
    _, _, _, _, boundary = radiation.geometry(json.loads(radiation.WIRING.read_bytes()))
    far = radiation.FarMeter(boundary, chart.edges.index(radiation.PROBE))
    a, b = chart.source
    result = []
    for i, word in enumerate(words):
        branches = {}
        for term in repair_terms(word.stocks[a], word.stocks[b], word.pointer[a, b]):
            field = ElectricField(word.pointer.keys(), word.pointer, faces=chart.faces)
            field.apply_term(a, b, term)
            output = word.stocks | {a: term.left, b: term.right}
            rho = {p: CHARGE_THIRDS[s] for p, s in output.items()}
            restored = chart.initial | dict.fromkeys(LEAD, WEAK_UP) | {a: WEAK_DOWN}
            clear = output == restored
            require(clear == (i == 0 and term.flux - term.prior_flux == -3), "Inconsistent complete tag read")
            branch = "cleared" if clear else ("strict_other" if term.collar is not None else "no_contact")
            output_word = Word(output, word.pointer | {(a, b): term.flux})
            links = tuple(zip(LEAD, LEAD[1:]))
            if clear:
                require(all(output_word.exchange(p, q) == output_word
                            and output_word.stocks[p] == output_word.stocks[q] for p, q in links),
                        "A lead term acts on the restored material word")
                zero_energy = Fraction(1)
            elif term.collar is not None:
                # The remaining lower weak single has a bright zero-energy guide mode.
                _, final_h = lead_sector(output_word, links)
                kernel, = final_h.nullspace()
                zero_energy = Fraction(kernel[0]**2 / kernel.dot(kernel))
                require(zero_energy == Fraction(1, 3), "Different zero-mode response on the retained charges")
            else:
                require(output_word == word, "A quiet service changed the high-energy double sector")
                zero_energy = Fraction(0)
            reads = []
            for tick in range(far.samples):
                require(field.divergence() == rho, "Output flux and stock charges disagree")
                reads.append(sp.Rational(field.read(*radiation.PROBE), 3))
                require(reads[-1] == -sp.Rational(field.read(*reversed(radiation.PROBE)), 3),
                        "The receiving observers disagree on the flight record")
                if tick + 1 < far.samples:
                    field.step(Fraction(radiation.H))
            energy = far.energy(reads)
            require(energy == (sp.Rational(35, 408) if clear else 0), "Wrong joint far energy")
            row = branches.setdefault(branch, {
                "probability": Fraction(), "far_seam_flux_e": list(map(str, reads)),
                "far_wave_energy": str(energy), "probability_of_zero_lead_energy": str(zero_energy),
            })
            require(row["far_seam_flux_e"] == list(map(str, reads)), "The collar affects the far readout")
            row["probability"] += Fraction(term.amplitude)**2
        require(sum(b["probability"] for b in branches.values()) == 1, "Missing contact readout")
        for branch in branches.values():
            branch["probability"] = str(branch["probability"])
        result.append(branches)
    return result


def rounded(value):
    return round(float(value), 9) or 0.0


def flight(twice_h, start, exposure, *, midpoint_record=False, closed_lead=False):
    h = np.asarray(twice_h, dtype=float) / 2
    if closed_lead:
        # Shuttering the mouth bond removes both its load cost and its odd projector.
        h[:2, :2] -= np.array([[8.5, -0.5], [-0.5, 8.5]])
    if midpoint_record:
        half = expm(-1j * h * (exposure / 2))
        incoming = half[:, start]
        # A first-bond flux copy resolves the mouth versus both farther positions.
        mouth = half[:, 0] * incoming[0]
        beyond = half[:, 1:] @ incoming[1:]
        return abs(mouth)**2 + abs(beyond)**2
    return abs(expm(-1j * h * exposure)[:, start])**2


def report():
    chart, ranks, words, twice_h = apparatus()
    branches = outcomes(chart, words)
    # At complete fast periods the middle-port amplitude vanishes for an outer launch.
    target = sin(pi * CYCLES * (1 - 17 / sqrt(297)) / 2)**2
    require(abs(flight(twice_h, 2, FAR_GATE)[0] - target) < 1e-12, "Incorrect predicted outer-port arrival")
    require(abs(flight(twice_h, 2, FAR_GATE, midpoint_record=True)[0] - target / 2) < 1e-12,
            "Intermediate position readout did not remove the two-path interference")
    require(abs(flight(twice_h, 1, FAST_PERIOD / 2)[0] - 4 / 297) < 1e-12,
            "Incorrect predicted middle-port arrival")
    cases = (
        ("outer_launch", 2, FAR_GATE, False, False, True),
        ("outer_half_exposure", 2, FAR_GATE / 2, False, False, True),
        ("middle_launch", 1, FAST_PERIOD / 2, False, False, True),
        ("midpoint_which_end_record", 2, FAR_GATE, True, False, True),
        ("closed_mouth_bond", 2, FAR_GATE, False, True, True),
        ("withheld_contact", 2, FAR_GATE, False, False, False),
        ("separated_zero_exposure", 2, 0, False, False, True),
        ("stationary_at_contact", 0, 0, False, False, True),
    )
    readings = []
    for name, start, exposure, midpoint, closed, service in cases:
        populations = flight(twice_h, start, exposure, midpoint_record=midpoint, closed_lead=closed)
        require(abs(sum(populations) - 1) < 1e-12, "A flight position was lost")
        weights = dict.fromkeys(("cleared", "strict_other", "no_contact", "service_withheld"), 0.)
        far_energy = 0.
        zero_energy = 0.
        if service:
            for population, column in zip(populations, branches, strict=True):
                for branch, response in column.items():
                    prob = population * float(Fraction(response["probability"]))
                    weights[branch] += prob
                    far_energy += prob * float(Fraction(response["far_wave_energy"]))
                    zero_energy += prob * float(Fraction(response["probability_of_zero_lead_energy"]))
        else:
            weights["service_withheld"] = 1.
        readings.append({
            "preparation": name, "launch_owner": LEAD[start], "material_exposure": rounded(exposure),
            "mouth_middle_outer_probabilities": list(map(rounded, populations)),
            "joint_probabilities": {k: rounded(v) for k, v in weights.items()},
            "zero_lead_energy_probability_after_tag_read": rounded(zero_energy),
            "expected_free_wave_energy_per_preparation": rounded(far_energy),
            "expected_lead_field_energy_change_during_flight": rounded((np.arange(3) @ populations - start) / 2),
        })
    # Enclose the sine argument at the specified exposure using pi/2 < 11/7.
    d = 10**12
    lower = sp.Rational(isqrt(297 * d**2), d)
    upper = lower + sp.Rational(1, d)
    phase_error = sp.Rational(11, 7) * max(abs(CYCLES * (1 - 17 / bound) - 1) for bound in (lower, upper))
    require(1 - phase_error**2 > sp.Rational(999970, 1000000), "Uncertified high-yield appointment")
    return {
        "aperture_sha256": APERTURE_SHA256, "wiring_sha256": radiation.WIRING_SHA256,
        "contact": list(chart.source), "contact_rank": 49, "lead_from_contact": list(LEAD),
        "lead_enrollment_ranks": ranks, "twice_material_generator": [list(map(int, row)) for row in twice_h.tolist()],
        "field_clock_step": str(radiation.H), "far_seam": list(radiation.PROBE),
        "far_calorimeter_by_position_and_outcome": branches,
        "fast_period_in_exchange_exposures": "4*pi/sqrt(297)",
        "outer_gate_periods": CYCLES, "outer_gate_arrival_strict_lower_bound": "0.999970",
        "middle_gate_joint_probability_exact": "2/297", "trials": readings,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = report()
    if args.verify:
        require(matches(HERE / "incoming-collision.json", record), "Different incoming collision record")
        print("Verified the separated charged approaches, native contact and distant energy readout.")
    else:
        print(json.dumps(record, indent=2))
