"""Resolve the actual emitted bath mode and test its particle dictionary."""
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.charged_leptons import (
    __main__ as source, detector,
)
from ...clock_readout import run_cli
from ...row_24.__main__ import count_interval

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]


def completions(energy):
    """Different per-product records with equal total energy, charge and momentum.

    These are countermodels to an inference from energy-only records. They are
    not alternative native production laws or simulated photon identifications.
    c=1; each entry is (energy, signed momentum, rest mass, electric charge).
    """
    return {
        "one_heavy_neutral": [[energy, 0, energy, 0]],
        "two_massless_neutrals": [[energy/2, energy/2, 0, 0],
                                  [energy/2, -energy/2, 0, 0]],
        "two_massive_neutrals": [[energy/2, math.sqrt(3)*energy/4, energy/4, 0],
                                 [energy/2, -math.sqrt(3)*energy/4, energy/4, 0]],
        "charged_conjugate_pair": [[energy/2, math.sqrt(3)*energy/4, energy/4, 1],
                                   [energy/2, -math.sqrt(3)*energy/4, energy/4, -1]],
    }


def inspect_row(row, *, parent, daughter, mode, starts):
    """Join archived mode and joint records only after their support is checked."""
    if row["start_tag_mode"] != [parent, 0]:
        raise ValueError("wrong parent or a preloaded reservoir")
    joint = np.asarray(row["accepted_refused__tag__no_soft_resolved__Yplus_minus"])
    modes = np.asarray(row["mode_counts_including_refusals"])
    if joint.shape != (2, 3, 3, 2) or joint.sum() != starts or modes.sum() != starts:
        raise ValueError("incomplete launch record")
    allowed = joint.copy()
    allowed[:, daughter, 2] = 0
    allowed[:, parent, 0] = 0
    if np.any(allowed) or np.any(np.delete(modes, [0, mode])):
        raise ValueError("the two-channel support required for joining the marginals failed")
    emitted = int(joint[:, daughter, 2, :].sum())
    if emitted != modes[mode] or starts - emitted != modes[0]:
        raise ValueError("mode and daughter records disagree on the same launch cohort")
    accepted = int(joint[0, daughter, 2].sum())
    refused = int(joint[1, daughter, 2].sum())
    return {"all_starts": starts, "accepted_emission": accepted,
            "refused_after_emission": refused, "inclusive_emission": emitted,
            "inclusive_probability_interval_99": count_interval(emitted, starts),
            "accepted_probability_interval_99": count_interval(accepted, starts),
            "inclusive_mode_counts": {"vacuum": int(modes[0]), "emitted": int(modes[mode])}}


def run():
    """Check same-release records and exhibit the unmeasured particle alternatives."""
    path = source.HERE / "results.json"
    raw = path.read_bytes()
    archive = json.loads(raw)
    starts = archive["shots_per_input"]
    words = source.source_words(json.loads(source.PRIOR.read_bytes()))
    charts = {}
    for name in ("L12", "L13"):
        recorded = archive["readings"][name]
        z = words[name]
        omega, _ = detector.mode_menu(z, source.source.OMEGA, True)
        np.testing.assert_allclose(omega, recorded["neutral_menu_including_vacuum"], rtol=0, atol=6e-12)
        starts_list = detector.cold_starts()
        panels, info = detector.passive(z, omega, starts_list)
        # Work from the actual connected component reached by the cold middle input.
        parent, daughter = 2, 1
        edges = info["resonant_connections"]
        reached = {(parent, 0)}
        while True:
            after = reached | {tuple(b) for a, b in edges if tuple(a) in reached}
            after |= {tuple(a) for a, b in edges if tuple(b) in reached}
            if after == reached:
                break
            reached = after
        products = sorted(reached - {(parent, 0)})
        if len(products) != 1 or products[0][0] != daughter:
            raise ValueError("the middle source does not have one resolved daughter-mode channel")
        mode = products[0][1]
        energy = float(omega[mode])
        if not energy >= detector.RESOLUTION:
            raise ValueError("the emitted mode is below the declared reservoir resolution")
        comparisons = []
        for station in recorded["stations"]:
            if station["order"] != [1, 2, 0]:
                raise ValueError("middle and terminal roles are unresolved")
            emitted_interval = station["long_neutral_pilot"]["short_and_long_neutral_intervals"][mode-1]
            lo, hi = emitted_interval
            if not lo <= energy <= hi or lo <= 0:
                raise ArithmeticError("the mode energy pilot does not enclose a positive emission")
            ep = station["standing"][parent]["interval"]
            ed = station["standing"][daughter]["interval"]
            # Intersect measured mode and charged-beat intervals under the checked
            # energy-conserving source implication, rather than discarding either.
            beat = [ep[0] - ed[1], ep[1] - ed[0]]
            intersection = [max(lo, beat[0]), min(hi, beat[1])]
            if intersection[0] > intersection[1]:
                raise ArithmeticError("the emitted clock and the charged beat disagree")
            stops = {}
            for stop in (96, 192):
                rows = station["arms"]["passive_matched"][str(stop)]["terminal_records"]
                row = next(r for r in rows if r["start_tag_mode"] == [parent, 0])
                result = inspect_row(row, parent=parent, daughter=daughter, mode=mode, starts=starts)
                panel = panels[stop]
                p = float(panel.kept[daughter, mode, parent] + panel.refused[daughter, mode, parent])
                if not result["inclusive_probability_interval_99"][0] <= p <= result["inclusive_probability_interval_99"][1]:
                    raise ArithmeticError("recomputed source probability misses its recorded count interval")
                result["computed_inclusive_emission_probability"] = p
                stops[str(stop)] = result
            comparisons.append({"neutral_clock_interval": emitted_interval,
                "charged_difference_interval": beat, "conserving_energy_interval": intersection,
                "stops": stops,
                "conditional_single_product_rest_mass_upper_c1": intersection[1]})
        alternatives = completions(energy)
        totals = {}
        for key, particles in alternatives.items():
            a = np.asarray(particles)
            residual = float(np.max(abs(a[:, 0]**2-a[:, 1]**2-a[:, 2]**2)))
            if residual > 1e-14 or np.any(a[:, 0] <= 0):
                raise ArithmeticError("countermodel fails its stated on-shell relation")
            totals[key] = {"energy": float(a[:, 0].sum()), "momentum": float(a[:, 1].sum()),
                "electric_charge": float(a[:, 3].sum()), "multiplicity": len(a),
                "max_individual_mass": float(a[:, 2].max()), "on_shell_residual": residual}
        for t in totals.values():
            if abs(t["energy"] - energy) > 1e-14 or t["momentum"] != 0 or t["electric_charge"] != 0:
                raise ArithmeticError("the countermodels changed an aggregate record")
        charts[name] = {"parent_tag": parent, "daughter_tag": daughter,
            "reachable_channels": sorted(reached), "mode": mode, "computed_energy": energy,
            "energy_over_middle_rest_line": energy / float(detector.energies(z)[parent]),
            "labs": comparisons, "kinematic_countermodels": alternatives, "total_records": totals}
    inputs = {"source_counts": path, "source_detector": Path(detector.__file__),
              "source_builder": Path(source.__file__), "protocol": HERE / "PROTOCOL.md",
              "analysis": HERE / "__main__.py"}
    return {"schema": "oph.mv.decay_product_dictionary.v1",
        "inputs": {k: {"path": str(p.relative_to(RER)), "sha256": sha256(p.read_bytes()).hexdigest()}
                   for k, p in inputs.items()},
        "execution": "Recomputed finite passive matrices from the enrolled source words; analyzed archived simulated draws; no fresh laboratory acquisition.",
        "summary": {k: {"mode": r["mode"], "emitted_energy": r["computed_energy"],
                      "energy_over_parent_line": r["energy_over_middle_rest_line"],
                      "inclusive_emission_at_192": [lab["stops"]["192"]["inclusive_emission"] for lab in r["labs"]]}
                    for k, r in charts.items()},
        "charts": charts,
        "unmeasured": ["individual emitted electric charge", "individual emitted momentum or dispersion", "particle multiplicity"],
        "conclusion": "The same-source emission and positive energy premises hold on the supplied conserving apparatus. Its aggregate records admit light, heavy and charged-pair products. A same-product current or mass theorem needs an additional measured antecedent."}


if __name__ == "__main__":
    run_cli(__file__, run)
