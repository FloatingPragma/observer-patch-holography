"""Measure thermal odds and regional entropy for the matched Level 13 charged tag."""

import argparse
from hashlib import sha256
import json

import numpy as np
from scipy.special import logit, xlogy
from scipy.stats import beta as beta_distribution

from .compact_lepton_tag import HERE, SOURCE

COMPACT = HERE / "compact-lepton-tag.json"
GUIDE = HERE / "charged-stock-guide.json"
RESULT = HERE / "compact-thermal-weight.json"
SHOTS = 4_194_304


def read(path):
    return json.loads(path.read_bytes())


def laplacian_chamber(n, edges):
    h = np.zeros((n, n))
    for a, b in edges:
        h[a, a] += 8.5
        h[b, b] += 8.5
        h[a, b] -= 0.5
        h[b, a] -= 0.5
    return h


def instruments():
    source = read(SOURCE)["measurements"]
    c = read(COMPACT)
    cells = c["actual_chamber_cells"]
    f = source[0]["fixture"]
    edges = [(12 * i + a, 12 * i + b) for i in range(4) for a, b in f["local_edges"]]
    for i, a, j, b in f["gateways"]:
        u, v = f["cells"][i]["offset"], f["cells"][j]["offset"]
        if u in cells and v in cells:
            edges.append((12 * cells.index(u) + a, 12 * cells.index(v) + b))
    assert len(edges) == 123
    h = laplacian_chamber(48, edges)
    for arm, m in enumerate(source):
        mode = np.zeros(48)
        off = arm * 12
        mode[off : off + 12] = m["fixture"]["partner_compact_mode"]
        support = np.flatnonzero(mode).tolist()
        subsets = {
            "inward_port": [off + m["fixture"]["partner_internal_port"]],
            "dark_mouth": [off + m["fixture"]["partner_gateway"]],
            "six_occupied_coordinates": support,
            "receiving_cell": list(range(off, off + 12)),
            "two_receivers": list(range(24)),
            "whole_chamber": list(range(48)),
        }
        meter = c["empty_background_energy_by_target"][("only_left", "only_right")[arm]]
        yield (
            "compact_" + str(arm + 1),
            h,
            mode,
            subsets,
            meter["measured_energy"],
            meter["controlled_clock_on_matched_tag_and_exposure"][-1][
                "absolute_frequency_from_principal_phase"
            ],
        )
    for arm, row in enumerate(read(GUIDE)["two_booked_guides"]):
        length = len(row["guide_coordinates"])
        h = laplacian_chamber(length, [(i, (i + 1) % length) for i in range(length)])
        mode = np.ones(length) / np.sqrt(length)
        subsets = {
            "birth_mouth": [0],
            "one_station": list(range(3)),
            "half_guide": list(range(length // 2)),
            "whole_guide": list(range(length)),
        }
        meter = next(r for r in row["observations"]["momentum_panels"] if r["j"] == 0)
        yield (
            "guide_" + str(length),
            h,
            mode,
            subsets,
            meter["measured_energy_from_edge_counts"],
            meter["phase_frequency_read"],
        )


def entropy(p):
    return float(-xlogy(p, p).sum())


def odds_interval(x, y):
    # Given x+y, a multinomial pair is binomial. Bonferroni allowance for 32
    # odds estimates across eight panels (two used by each panel).
    tail = 0.01 / 64
    low = beta_distribution.ppf(tail, x, y + 1)
    high = beta_distribution.ppf(1 - tail, x + 1, y)
    return np.array([logit(low), np.log(x / y), logit(high)])


def group_odds(energies, energy, inverse_temp, rng):
    # These form a joint projective readout: vacuum, the marked ray, and the
    # unmarked eigenspaces, with their multiplicities recorded separately.
    values, counts = np.unique(np.round(energies, 9), return_counts=True)
    at = np.flatnonzero(np.isclose(values, energy, rtol=0, atol=1e-7))
    assert len(at) == 1
    counts[at[0]] -= 1
    refs = [
        (float(x), int(d))
        for x, d in zip(values, counts, strict=True)
        if d and abs(x - energy) > 1e-7
    ]
    levels = [(0.0, 1), (energy, 1)] + [
        (float(x), int(d)) for x, d in zip(values, counts, strict=True) if d
    ]
    weights = np.array([d * np.exp(-inverse_temp * x) for x, d in levels])
    readings = rng.multinomial(SHOTS, weights / weights.sum())
    low, high = [levels.index(x) for x in (refs[0], refs[-1])]
    el, gl = levels[low]
    eh, gh = levels[high]
    inv = (odds_interval(readings[low], readings[high]) - np.log(gl / gh)) / (eh - el)
    od = odds_interval(readings[0], readings[1])
    assert inv[0] > 0 and od[0] > 0
    return {
        "issued": SHOTS,
        "spectrometer_energy_rank_counts": [
            [e, g, int(k)] for (e, g), k in zip(levels, readings, strict=True)
        ],
        "temperature_calibration_group_indices": [low, high],
        "inverse_temperature_from_two_other_charged_levels": inv.tolist(),
        "gap_from_vacuum_and_tag_odds_99_joint": [
            float(od[0] / inv[2]),
            float(od[1] / inv[1]),
            float(od[2] / inv[0]),
        ],
    }


def regional_readout(sigma, mode, sites, pv, inverse_temp, eps, rng):
    block = sigma[np.ix_(sites, sites)]
    ray = mode[sites]
    w = float(ray @ ray)
    blank = 1 - float(np.trace(block))
    vals, vecs = np.linalg.eigh(block)
    assert vals.min() > 0 and blank > 0
    slope = w * np.log(blank) - np.dot((vecs.T @ ray) ** 2, np.log(vals))
    # Sharp port reads discard position coherences before entropy is formed.
    sharp = np.r_[blank, np.diag(block)]
    dv = np.r_[-w, ray**2]
    port_slope = -dv @ np.log(sharp)
    binary_slope = w * (np.log(blank) - np.log1p(-blank))
    pred = sharp + eps * dv
    before = rng.multinomial(SHOTS, sharp)
    after = rng.multinomial(SHOTS, pred)
    measured_entropy = entropy(after / SHOTS) - entropy(before / SHOTS)
    moved = np.linalg.eigvalsh(block + eps * np.outer(ray, ray))
    delta = entropy(np.r_[blank - eps * w, moved]) - entropy(np.r_[blank, vals])
    # Compute quantum relative entropy independently by tracing perturbed
    # density against log(reference) in the reference spectral basis.
    diag = vals + eps * (vecs.T @ ray) ** 2
    rel = (
        -entropy(np.r_[blank - eps * w, moved])
        - (blank - eps * w) * np.log(blank)
        - diag @ np.log(vals)
    )
    assert abs(delta + rel - eps * slope) < 1e-11
    return {
        "ports": sites,
        "tag_probability_inside": w,
        "near_reference_coherent_modular_slope_over_beta": float(slope / inverse_temp),
        "near_reference_port_resolved_slope_over_beta": float(
            port_slope / inverse_temp
        ),
        "near_reference_occupied_only_slope_over_beta": float(
            binary_slope / inverse_temp
        ),
        "finite_coherent_entropy_change_nats": delta,
        "finite_coherent_relative_entropy_nats": float(rel),
        "finite_port_resolved_entropy_change_theory": entropy(pred) - entropy(sharp),
        "finite_port_resolved_entropy_change_sample": measured_entropy,
        "baseline_blank_and_each_port_counts": before.tolist(),
        "insertion_blank_and_each_port_counts": after.tolist(),
        "shots_per_arm": SHOTS,
    }


def run():
    rng = np.random.default_rng(202612020224)
    blank_rng = np.random.default_rng(202612020225)
    results = {}
    for name, h, mode, subsets, edge_energy, clock_energy in instruments():
        ev, v = np.linalg.eigh(h)
        E = float(mode @ h @ mode)
        assert np.allclose(h @ mode, E * mode) and np.isclose(mode @ mode, 1)
        panels = []
        for b in (1 / 32, 1 / 16):
            weights = np.exp(-b * ev)
            pv = float(1 / (1 + weights.sum()))
            sigma = (v * (pv * weights)) @ v.T
            pt = pv * np.exp(-b * E)
            assert np.allclose(sigma @ mode, pt * mode)
            eps = pv / 2
            fraction_panels = []
            for frac in (0.001, 0.01, 0.1, 0.5, 1.0):
                x = frac * pv
                # Only the vacuum and this individual ray change.
                initial = np.array([pv, pt])
                updated = np.array([pv - x, pt + x])
                ds = entropy(updated) - entropy(initial)
                D = float(xlogy(updated, updated / initial).sum())
                assert abs(ds + D - b * x * E) < 1e-12
                fraction_panels.append(
                    {
                        "fraction_of_vacuum_weight_moved": frac,
                        "epsilon": x,
                        "entropy_slope_over_beta": ds / (b * x),
                        "relative_entropy_correction_per_insertion_over_beta": D
                        / (b * x),
                        "corrected_energy": (ds + D) / (b * x),
                    }
                )
            regional = {
                key: regional_readout(sigma, mode, sites, pv, b, eps, rng)
                for key, sites in subsets.items()
            }
            for key, region in regional.items():
                if not np.isclose(region["tag_probability_inside"], 1):
                    continue
                # Every tagged ray is wholly supported here. The local blank
                # also includes all occupied stocks outside this region.
                sites = subsets[key]
                local_blank = 1 - np.trace(sigma[np.ix_(sites, sites)])
                categories = np.maximum(
                    0, [pv, local_blank - pv, pt, 1 - local_blank - pt]
                )
                nglobal, nexterior, ntag, nrest = blank_rng.multinomial(
                    SHOTS, categories
                )
                blank_bias = np.log(local_blank / pv) / b
                assert (
                    abs(
                        region["near_reference_coherent_modular_slope_over_beta"]
                        - blank_bias
                        - E
                    )
                    < 1e-8
                )
                local_odds = np.log((nglobal + nexterior) / ntag) / b
                read_bias = np.log((nglobal + nexterior) / nglobal) / b
                region["corroborated_vacancy_and_tag_readout"] = {
                    "category_counts_vacuum_exterior_only_local_tag_other": [
                        int(nglobal),
                        int(nexterior),
                        int(ntag),
                        int(nrest),
                    ],
                    "exact_local_vacancy_coarsening_bias": float(blank_bias),
                    "local_blank_to_tag_odds_over_beta": float(local_odds),
                    "exterior_vacancy_correction_over_beta": float(read_bias),
                    "corrected_gap_over_prescribed_beta": float(local_odds - read_bias),
                }
            complete = list(regional.values())[-1]
            assert (
                abs(complete["near_reference_coherent_modular_slope_over_beta"] - E)
                < 1e-8
            )
            # A common offset on every one-stock word leaves the relative odds
            # of all one-stock reference levels and their thermometer unchanged.
            mu = 8
            w_mu = np.exp(-b * (ev - mu))
            p0_mu = 1 / (1 + w_mu.sum())
            pt_mu = p0_mu * np.exp(-b * (E - mu))
            alt_gap = np.log(p0_mu / pt_mu) / b
            assert abs(alt_gap - (E - mu)) < 1e-10
            maxmix_gap = np.log(pv / ((1 - pv) / len(ev))) / b
            panels.append(
                {
                    "prescribed_beta": b,
                    "thermal_vacancy_probability": pv,
                    "thermal_ray_probability": float(pt),
                    "independent_pointer_odds": group_odds(ev, E, b, rng),
                    "finite_full_chamber_insertions": fraction_panels,
                    "regional_readouts_at_half_vacuum_transfer": regional,
                    "same_temperature_with_number_chemical_potential_8": float(alt_gap),
                    "same_vacancy_frequency_uniform_one_stock_slope_over_beta": float(
                        maxmix_gap
                    ),
                }
            )
        results[name] = {
            "rank_vacuum_plus_one_stock": len(mode) + 1,
            "target_energy": E,
            "independently_saved_edge_energy": edge_energy,
            "independently_saved_clock_frequency": clock_energy,
            "panels": panels,
        }
    return {
        "input_sha256": {
            str(path.name): sha256(path.read_bytes()).hexdigest()
            for path in (SOURCE, COMPACT, GUIDE)
        },
        "scope": "Bath is prepared on vacuum plus one weak-lower stock, at declared zero chemical potential. Terminal v3 records fix the source and charts. The Gibbs bath, tag return projector and thermal spectral comparisons are collider instruments.",
        "matched_sources_and_supports": results,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.verify:
        expected = read(RESULT)

        def compare(a, b):
            if isinstance(a, dict):
                return a.keys() == b.keys() and all(
                    compare(v, b[k]) for k, v in a.items()
                )
            if isinstance(a, list):
                return len(a) == len(b) and all(
                    compare(x, y) for x, y in zip(a, b, strict=True)
                )
            if isinstance(a, float):
                return bool(np.isclose(a, b, rtol=1e-9, atol=1e-10))
            return a == b

        if not compare(result, expected):
            raise ValueError("Collider thermal weight comparison changed")
        print(
            "Verified eight bath panels, independently calibrated spectral odds, regional entropy readouts and two reference controls."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
