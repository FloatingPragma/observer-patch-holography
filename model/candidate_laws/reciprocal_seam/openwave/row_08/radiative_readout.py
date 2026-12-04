"""Reconstruct the outgoing field energy from one distant Level 202 seam."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ...electric import CHARGE_THIRDS, ElectricField, repair_terms
from ..receipts import matches
from ..row_04.released_phase import WIRING, WIRING_SHA256, load_chart
from ..row_30.collective_response import H, PROBE, geometry


HERE = Path(__file__).resolve().parent
QUANTUM = sp.Rational(1, 2**24)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def optics(electric, magnetic, boundary):
    """Conserved field quadratic in whole-charge rather than third-charge units."""
    return (electric.dot(electric) + magnetic.dot(magnetic - H * boundary.T * electric)) / 2


class FarMeter:
    """The far seam's consecutive sharp readings determine the free packet energy."""

    def __init__(self, boundary, edge):
        rank = boundary.cols
        gram = boundary.T * boundary
        identity = sp.eye(rank)
        # E = C a plus an arbitrary static word. The six radiative coordinates are (a, B).
        self.transfer = (identity - H**2 * gram).row_join(H * identity).col_join(
            (-H * gram).row_join(identity)
        )
        self.metric = gram.row_join(-H * gram / 2).col_join((-H * gram / 2).row_join(identity))
        require(self.metric.is_positive_definite and self.transfer.T * self.metric * self.transfer == self.metric,
                "The proposed free-packet energy fails its conservation or positivity test")
        read = boundary[edge, :].row_join(sp.zeros(1, rank))
        samples = 2 * rank + 1
        self.observation = sp.Matrix.vstack(*(read * self.transfer**n for n in range(samples)))
        differences = sp.eye(samples)[1:, :] - sp.eye(samples)[:-1, :]
        observation = differences * self.observation
        self.determinant = observation.det()
        require(self.determinant != 0, "One far seam cannot distinguish every free field mode")
        self.decoder = observation.inv() * differences
        self.samples = samples

    def energy(self, read):
        coords = self.decoder * sp.Matrix(read)
        return coords.dot(self.metric * coords) / 2

    def rounded_interval(self, readings):
        rounded = sp.Matrix([QUANTUM * round(value / QUANTUM) for value in readings])
        coords = self.decoder * rounded
        radii = self.decoder.applyfunc(abs) * sp.ones(self.samples, 1) * QUANTUM / 2
        # The seven recorded readings each lie in a known half-bin interval.
        center = coords.dot(self.metric * coords) / 2
        error = radii.dot((self.metric * coords).applyfunc(abs))
        error += radii.dot(self.metric.applyfunc(abs) * radii) / 2
        return max(0, center - error), center + error


def native_read(chart, stock, start, term, meter, boundary, divergence, projector):
    """Retain the complete endpoints and signed far reads on one conditional native record."""
    a, b = chart.source
    field = ElectricField(chart.edges, dict(zip(chart.edges, map(Fraction, 3 * start), strict=True)),
                          faces=chart.faces)
    if term is not None:
        field.apply_term(a, b, term)
        stock = stock | {a: term.left, b: term.right}
    expected = sp.Matrix([sp.Rational(CHARGE_THIRDS[stock[p]], 3) for p in chart.sites])
    require(term is None or all(len(repair_terms(stock[p], stock[q])) == 1 for p, q in chart.edges),
            "The released material still has a strict primary contact")
    readings = []
    for tick in range(meter.samples):
        electric = sp.Matrix([sp.Rational(field.read(*edge), 3) for edge in chart.edges])
        magnetic = sp.Matrix([sp.Rational(field._magnetic[face], 3) for face in chart.faces])
        packet = optics(projector * electric, magnetic, boundary)
        total = optics(electric, magnetic, boundary)
        require(divergence * electric == expected, "Field and material charge disagree")
        require(field.read(*PROBE) == -field.read(*reversed(PROBE)), "Far observers disagree on the flux")
        readings.append(sp.Rational(field.read(*PROBE), 3))
        if tick == 0:
            released_energy, released_packet = total, packet
        require((total, packet) == (released_energy, released_packet), "A free field energy changed")
        if tick + 1 < meter.samples:
            field.step(Fraction(H))
    require(meter.energy(readings) == released_packet, "Far and complete-aperture calorimeters disagree")
    interval = meter.rounded_interval(readings)
    require(interval[0] <= released_packet <= interval[1], "Finite-resolution read missed the exact energy")
    return {
        "post_material_on_source": [stock[a], stock[b]],
        "far_flux_e": list(map(str, readings)),
        "far_energy": str(released_packet),
        "far_energy_from_24_bit_reads_interval": list(map(str, interval)),
        "total_field_energy_after": str(released_energy),
    }


def report():
    chart = load_chart()
    wiring = json.loads(WIRING.read_bytes())
    manifest = (HERE.parents[1] / "runs" / "level202-r7904" / "manifest.json").read_bytes()
    require(sha256(manifest).hexdigest() == wiring["manifestSHA256"]
            and json.loads(manifest)["release"] == "20261203-electric-seams-v1",
            "The field aperture is not from the specified electric release")
    edges, _, sites, divergence, boundary = geometry(wiring)
    gram = boundary.T * boundary
    require(boundary.rank() == len(edges) - divergence.rank() and divergence * boundary == sp.zeros(len(sites), 3),
            "The enclosed face aperture has an unmeasured cycle sector")
    projector = boundary * gram.inv() * boundary.T
    far = FarMeter(boundary, edges.index(PROBE))
    a, b = chart.source
    j = edges.index((a, b))
    impulse = sp.zeros(len(edges), 1)
    impulse[j] = -1
    wave = projector * impulse
    longitudinal = impulse - wave
    resistance = longitudinal.dot(longitudinal)
    gradient = sp.Matrix(chart.gradient) / 3
    restored = gradient + longitudinal
    baseline = chart.initial | {a: WEAK_DOWN, b: WEAK_UP}
    output_charge = sp.Matrix([sp.Rational(CHARGE_THIRDS[baseline[p]], 3) for p in sites])
    require(divergence * restored == output_charge and boundary.T * restored == sp.zeros(3, 1),
            "The restored reference has the wrong charge or curl")
    require(wave.dot(wave) == 1 - resistance, "The single-link work split misses a sector")

    trials = []
    for seed in (-1, 0, 1):
        start = gradient + seed * wave
        source_energy = start.dot(start) / 2
        inputs = repair_terms(VACANT, DOUBLE, Fraction(3 * start[j]))
        # Keep each collar result as well as both sharp material branches.
        require(sum(t.amplitude**2 for t in inputs) == 1, "Incomplete strict readout")
        outcomes = {}
        for term in inputs:
            require((term.left, term.right) in ((WEAK_DOWN, WEAK_UP), (WEAK_UP, WEAK_DOWN)),
                    "Unregistered material outcome on the strict service")
            key = "cleared" if (term.left, term.right) == (WEAK_DOWN, WEAK_UP) else "retained"
            measured = native_read(chart, chart.initial, start, term, far, boundary, divergence, projector)
            if key not in outcomes:
                outcomes[key] = {"measurement": measured, "branches": []}
            require(outcomes[key]["measurement"] == measured, "Collar coin affects the far reading")
            outcomes[key]["branches"].append({"collar": list(term.collar), "amplitude": str(term.amplitude)})
        for key, outcome in outcomes.items():
            reading = outcome["measurement"]
            clear = int(key == "cleared")
            energy = sp.Rational(reading["far_energy"])
            require(energy == (seed + clear)**2 * (1 - resistance) / 2,
                    "The receiver rejects the source energy prediction")
            require(sum(Fraction(t["amplitude"])**2 for t in outcome["branches"]) == Fraction(1, 2),
                    "Unexpected sharp-branch probability")
            outcome["probability_per_strict_input"] = "1/2"
            outcome["change_in_total_field_energy"] = str(sp.Rational(reading["total_field_energy_after"]) - source_energy)
        trials.append({"incoming_cycle_multiple": seed, "initial_total_field_energy": str(source_energy),
                       "outcomes": outcomes})
    held = native_read(chart, chart.initial, gradient, None, far, boundary, divergence, projector)
    quiet = native_read(chart, baseline, restored, repair_terms(WEAK_DOWN, WEAK_UP, Fraction(3 * restored[j]))[0],
                        far, boundary, divergence, projector)
    require(trials[0]["initial_total_field_energy"] == trials[2]["initial_total_field_energy"],
            "The opposite circulation controls differ in starting field energy")
    require(quiet["far_flux_e"] == trials[0]["outcomes"]["cleared"]["measurement"]["far_flux_e"]
            and held["far_flux_e"] == trials[1]["outcomes"]["retained"]["measurement"]["far_flux_e"],
            "The static controls disagree with their matched output")
    # Measure lag against the same source with its strict service withheld.
    r = trials[1]["outcomes"]["cleared"]["measurement"]
    contrast = [sp.Rational(v) - sp.Rational(ref) for v, ref in zip(r["far_flux_e"], held["far_flux_e"], strict=True)]
    return {
        "manifest_sha256": wiring["manifestSHA256"], "wiring_sha256": WIRING_SHA256,
        "shard": wiring["run"], "source": list(chart.source), "service_rank": wiring["source"]["rank"],
        "archive_source_outward_thirds": wiring["source"]["outward"], "far_seam": list(PROBE),
        "field_step": str(H), "energy_unit": "native squared-field unit with signed flux measured in e",
        "effective_resistance": str(resistance),
        "initial_relative_electrostatic_energy": str(resistance / 2),
        "stationary_reference_field_energy": str(restored.dot(restored) / 2),
        "clear_minus_held_far_flux_e": list(map(str, contrast)),
        "first_far_contrast_tick": next(n for n, value in enumerate(contrast) if value),
        "far_six_difference_determinant": str(far.determinant), "far_flux_bin_e": str(QUANTUM),
        "held_strict_input": held, "ordinary_restored_reference": quiet, "trials": trials,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = report()
    if args.verify:
        require(matches(HERE / "radiative-readout.json", data), "Different remote field-energy record")
        print("Verified both strict outcomes, incoming field controls and the seven-read far calorimeter.")
    else:
        print(json.dumps(data, indent=2))
