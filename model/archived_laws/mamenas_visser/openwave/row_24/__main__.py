"""Count registered products and compare the same-source lifetime and flavour predictions."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from ..clock_readout import run_cli

ROOT = Path(__file__).resolve().parents[5]
FAMILY = Path("model/experiments/mamenas_visser_family_measurements")
LOCAL = Path("model/candidate_laws/mamenas_visser/openwave")
SOURCES = {
    "returns": FAMILY / "electron_prediction/identity",
    "release": LOCAL / "row_09",
    "flight": FAMILY / "neutrinos",
    "endpoint": LOCAL / "observer_metrology/neutrino",
    "recoil": LOCAL / "observer_metrology/mass",
    "roles": FAMILY / "electron_prediction/cyclic_service",
    "cold": FAMILY / "family_hypotheses/charged_leptons",
    "weak": FAMILY / "assignments/leptons",
    "pair": FAMILY / "quarks/mass",
    "mesons": LOCAL / "observer_metrology/mesons",
}
# More than all reported raw-bin, difference and weighted-mean tests combined.
ALPHA = 0.01
ALLOWANCE = 4096
TAIL = ALPHA / (2 * ALLOWANCE)


def count_interval(hits, starts):
    """Exact two-sided binomial limits for one i.i.d. setting."""
    hits, starts = int(hits), int(starts)
    assert 0 <= hits <= starts and starts > 0
    return [
        0.0 if hits == 0 else float(beta.ppf(TAIL, hits, starts - hits + 1)),
        1.0 if hits == starts else float(beta.isf(TAIL, hits + 1, starts - hits)),
    ]


def zero_upper(starts):
    """One-sided upper bound on the exposure-weighted mean after all failures."""
    return -math.expm1(math.log(ALPHA / ALLOWANCE) / starts)


def contrast(counts, sizes, weights):
    """Hoeffding for independent banks, allowing different probabilities per bank."""
    point = sum(w * k / n for k, n, w in zip(counts, sizes, weights, strict=True))
    sq = sum(w*w / n for w, n in zip(weights, sizes, strict=True))
    delta = math.sqrt(-math.log(TAIL) * sq / 2)
    return [point, point - delta, point + delta]


def circular_charge(rec):
    n = rec["shots_per_bank"]
    assert rec["slots"] == ["positive_circular", "axial_host", "negative_circular"]
    ans = []
    for lab in rec["labs"]:
        rows = lab["rows"]
        settings = [[r["port"], r["mesh"]] for r in rows]
        out = {"seed": lab["seed"], "port_mesh": settings}
        for mode in ("product", "source_coupled"):
            # Y signed mean changes by twice the yes-rate change. The half-difference
            # between opposite field settings is the raw field-odd Y response.
            hits = [
                [r["neighbor_contact"]["charge"][mode][s]["banks"][b]["positive_xy"][1]
                 for s in (0, 2) for b in (0, 1)] for r in rows
            ]
            m = len(rows)
            weights = [-1/m, 1/m, 1/m, -1/m] * m
            out[mode] = {"Y_positive_by_setting": hits, "n_per_polarity": n,
                         "circular_minus_trial_conjugate": contrast(
                             np.ravel(hits), [n]*(4*m), weights)}
        ans.append(out)
    return ans


def light_release(rec):
    n = rec["shots"]
    ans = []
    for lab in rec["labs"]:
        out = {}
        for name, stop in (("alternating", "8"), ("exchange", "1")):
            bank = lab["releases"][name]["parent_by_receiver"]
            hits, joint = {}, {}
            for temp in ("hot", "cold"):
                counts = np.asarray(bank[temp][stop]["draws"])
                assert counts.sum() == n
                hits[temp] = int(counts[:, 2].sum())
                joint[temp] = int(counts[:2, 2].sum())
            out[name] = {"visits": int(stop), "starts_each": n, "positive_receiver": hits,
                         "parent_below_plus_and_positive_receiver": joint,
                         "hot_minus_cold": contrast(list(hits.values()), [n]*2, [1, -1])}
        ans.append(out)
    return ans


def tagged_flight(rec):
    n = rec["shots_per_terminal_setting"]
    tags = {t["lot"]: t for t in rec["tag_code_key_after_readout"]}
    ans = []
    for lab in rec["labs"]:
        out = {}
        for arm in ("native", "swap", "swap_phase"):
            best = None
            for run in lab["terminal_banks"]:
                conj = int(tags[run["lot"]]["conjugate_frame"])
                for e in run["energy_runs"]:
                    energy = e["energy_setting"]
                    blank = lab["source_off_tag_counts_conjugate_energy_arm"][f"{conj}_{energy}_{arm}"]
                    for r, (h, b) in enumerate(zip(e["receiver_counts_by_arm"][arm],
                                                    blank, strict=True), 1):
                        assert sum(h) == sum(b) == n and len(h) == len(b) == 3
                        # For three complete outcomes, TV is the largest absolute component.
                        delta = max(abs(int(x)-int(y)) for x,y in zip(h, b, strict=True))
                        if best is None or delta > best["max_count_difference"]:
                            best = {"max_count_difference": delta, "lot": run["lot"],
                                    "energy_dial": energy, "seams": r, "source": h, "blank": b}
            error = math.sqrt(-math.log(TAIL)/n)
            tv = best["max_count_difference"]/n
            out[arm] = {**best, "starts_each": n, "max_TV": tv,
                        "max_TV_bounds": [max(0, tv-error), min(1, tv+error)]}
        ans.append(out)
    return ans


def flavour_angles(weights, names):
    e, m, t = (weights[k] for k in names)

    def polar(x, y):
        return math.degrees(math.atan2(math.sqrt(x), math.sqrt(y)))

    def angle_ratio(x, y):
        return [polar(x[0], y[0]), polar(x[1], y[2]), polar(x[2], y[1])]

    def angle_13(x):
        return math.degrees(math.asin(math.sqrt(x)))

    return {
        "12": angle_ratio(e[1], e[0]),
        "13": [angle_13(x) for x in e[2]],
        "23": angle_ratio(m[2], t[2]),
    }


def mixture_vertices(standards, tag):
    """Exact rational vertices in (w0,w1), with w2 fixed by normalization."""
    scale = 10**10

    def outward(pair):
        return (max(0, math.floor(pair[0]*scale)-1),
                min(scale, math.ceil(pair[1]*scale)+1))

    si = [[outward(p) for p in row] for row in standards]
    ti = [outward(p) for p in tag]
    planes = [(-1, 0, 0), (0, -1, 0), (1, 1, 1)]
    for b, (lo, hi) in zip(si[:2], ti[:2], strict=True):
        # sum_i w_i * s_i,low <= t_high; sum_i w_i * s_i,high >= t_low.
        planes.append((b[0][0]-b[2][0], b[1][0]-b[2][0], hi-b[2][0]))
        planes.append((b[2][1]-b[0][1], b[2][1]-b[1][1], b[2][1]-lo))
    vertices = set()
    for (a,b,c),(d,e,f) in combinations(planes, 2):
        det = a*e-b*d
        if det == 0:
            continue
        x, y = Fraction(c*e-b*f, det), Fraction(a*f-c*d, det)
        if all(u*x + v*y <= h for u,v,h in planes):
            vertices.add((x, y, 1-x-y))
    if not vertices:
        raise ValueError("Incompatible calibration or tag readings")
    held = [[Fraction(k, scale) for k in pair] for pair in si[2]]
    prediction = [
        float(ext(sum(w[i]*held[i][j] for i in range(3)) for w in vertices))
        for j, ext in enumerate((min, max))
    ]
    return vertices, prediction


def endpoint_mix(rec):
    """Unfold two training thresholds, using the third as a held consistency check."""
    ans = []
    for lab in rec["labs"]:
        meter = lab["independent_mixing_meter"]
        n = meter["shots"]
        stand = np.array(meter["mass_standard_passes"])
        stdlim = np.array([[count_interval(x, n) for x in row] for row in stand])
        assert stand.shape == (3, 3)
        tags = {}
        for tag, hits in meter["tag_passes"].items():
            read = np.array([count_interval(c, n) for c in hits])
            weights = np.linalg.solve(np.vstack((stand[:2]/n, np.ones(3))),
                                      [hits[0]/n, hits[1]/n, 1])
            # Projections of a simplex with uncertain nonnegative emission standards.
            # For any feasible true w, sum_i w_i*s_i lies between the two envelopes.
            vertices, pred = mixture_vertices(stdlim, read)
            ranges = [[value, float(min(w[i] for w in vertices)),
                       float(max(w[i] for w in vertices))] for i, value in enumerate(weights)]
            assert max(pred[0], read[2, 0]) <= min(pred[1], read[2, 1])
            tags[tag] = {"hits": hits, "mass_slot_probabilities": ranges,
                         "held_window_prediction": pred, "held_window_read": read[2].tolist()}
        allowed = {}
        for names in permutations(rec["charged_tag_labels"]):
            allowed["".join(names)] = flavour_angles(
                {k:t["mass_slot_probabilities"] for k,t in tags.items()}, names)
        ref = meter["Daya_Bay_electron_third_weight_central_and_three_quoted_errors"]
        ans.append({"n_per_meter": n, "standard_counts": stand.tolist(), "tags": tags,
                    "e_mu_tau_permutation_angles_degrees": allowed, "electron_heavy_reference": ref})
    return ans


def inertial(rec, roles):
    masses = {int(k): v["common_finite_mass"] for k,v in rec["consensus"].items()}
    assert set(masses) == {1, 2, 4, 10}
    targets = rec["PDG_charged_lepton_ratios"]
    passes = []
    for e, m, t in permutations(masses, 3):
        r1 = [masses[m][1]/masses[e][2], masses[m][2]/masses[e][1]]
        r2 = [masses[t][1]/masses[m][2], masses[t][2]/masses[m][1]]
        passes.append((r1[0] <= targets["mu/e"] <= r1[1],
                       r2[0] <= targets["tau/mu"] <= r2[1]))
    span = max(v[2] for v in masses.values())/min(v[1] for v in masses.values())
    chart = {}
    for key, data in roles["runs"].items():
        pairs = []
        for lab in data["meshes"]["64"]["labs"]:
            ordered = [lab["physical"][k] for k in ("stable", "middle", "upper")]
            assert [v["tag"] for v in ordered] == [1, 2, 0]
            values = [v["recoil"][0] for v in ordered]
            ratios = []
            for lighter, heavier in zip(values[:-1], values[1:], strict=True):
                mi, ma = lighter["counting_interval"]
                hi, ha = heavier["counting_interval"]
                ratios.append([heavier["MeV_c2"]/lighter["MeV_c2"], hi/ma, ha/mi])
            pairs.append({"mass_MeV_per_c2": values, "adjacent_ratios": ratios})
        chart[key] = pairs
    return {"optical_chart_masses": {str(k):v for k,v in masses.items()}, "target": targets,
            "permutations": len(passes), "passing_both_ratios": sum(all(x) for x in passes),
            "mass_span_upper": span, "physical_span_over_maximum": math.prod(targets.values())/span,
            "separate_charged_chart_with_middle_anchor": chart}


def pair_meter(native, fine):
    n = native["shots_per_tuning_and_basis"]
    ans = []
    for lab, refined in zip(native["labs"], fine["labs"], strict=True):
        raw = lab["native_without_work_coupling"]
        depleted = attempts = 0
        for cell in raw.values():
            b = np.asarray(cell["bins"])
            assert b.shape == (26, 4, 4) and np.all(b.sum(axis=-1) == n)
            depleted += int(b[:, :, 2:].sum())
            attempts += int(b.sum())
        assert depleted == 0
        primary = np.asarray(lab["additive"]["CE"]["bins"])
        a = primary[:, :, 2:].sum(axis=(1,2))
        best = int(np.argmax(a))
        ans.append({"native_sector_pairs": list(raw), "native_depleted": depleted,
                    "native_starts": attempts, "native_pooled_upper": zero_upper(attempts),
                    "changed_CE_meter_highest_yield": [native["tuning_grid"][best], int(a[best]), 4*n],
                    "integer_rectangles_zero_total": [refined["original_count_only"]["integer_zero"],
                                                      refined["original_count_only"]["all_rectangles"]],
                    "heavy_to_heavy_light_splitting_ratios": {
                        k:v["comparison"]["bottom_over_charm"] for k,v in refined["arms"].items()}})
    return ans


def signed_current(rec):
    n = rec["starts_per_condition"]
    ans = []
    for lab in rec["labs"]:
        arms = {}
        for name in rec["arms"]:
            starts = remote = converted = signed = 0
            for row in lab["raw"]:
                slot, _ = row["launch_slot_family"]
                if row["arm"] != name or slot != 1:
                    continue
                table = np.asarray(row["active_counts_outslot_family_pointer"])
                assert table.shape == (3, 3, 3) and table.sum() == row["active_ab_minus"]
                assert table.sum() + row["idle_ab_plus_stayed_at_source"] == n
                starts += n
                if row["active_detector_station"] == row["receiver_port"]:
                    remote += int(table.sum())
                    converted += int(table[0].sum())
                    # Slot 1 -> slot 0 needs -1 in sector 0 and +1 in sector 1.
                    p = 2 * row["sector"]
                    signed += int(table[0, :, p].sum())
            arms[name] = {"charged_slot_starts": starts, "remote_material": remote,
                          "remote_slot_change": converted, "remote_correct_pointer_and_change": signed,
                          "signed_per_start": signed/starts,
                          "signed_pooled_upper_if_zero": zero_upper(starts) if not signed else None}
        ans.append(arms)
    return ans


def middle_decays(rec):
    """All launches, including refusal histories, at the independent terminal appointments."""
    n = rec["shots_per_input"]
    ans = {}
    for chart, level in rec["readings"].items():
        labs = []
        for station in level["stations"]:
            arms = {}
            for arm in ("passive_matched", "cold_passive_grid"):
                if arm not in station["arms"]:
                    continue
                obs = {}
                for t, panel in station["arms"][arm].items():
                    totals = {}
                    for row in panel["terminal_records"]:
                        tag, mode = row["start_tag_mode"]
                        if mode:
                            continue
                        b = np.asarray(row["accepted_refused__tag__no_soft_resolved__Yplus_minus"])
                        assert b.shape == (2, 3, 3, 2) and b.sum() == n
                        totals[str(tag)] = b[:, :, 2, :].sum(axis=(0, 2)).tolist()
                    assert set(totals) == {"0", "1", "2"}
                    obs[t] = totals
                k = [obs[t]["2"][1] for t in ("96", "192")]
                reverse = obs["192"]["1"][2]
                arms[arm] = {"starts_per_tag_time": n, "resolved_by_start_and_end": obs,
                             "middle_to_lower_counts_96_192": k,
                             "middle_to_lower_P192_minus_2P96": contrast(k,[n,n],[-2,1]),
                             "cold_192_forward_minus_reverse": contrast([k[1],reverse],[n,n],[1,-1]),
                             "reverse_upper_when_zero": zero_upper(n) if reverse == 0 else None}
            labs.append(arms)
        ans[chart] = {"charged_energies_in_tag_order": level["charged_chart_energies"], "labs": labs}
    return ans


def run():
    """Read original detector banks and conservatively propagate their sampling error."""
    records, provenance = {}, {}
    for name, path in SOURCES.items():
        relative = path / "results.json"
        raw = (ROOT / relative).read_bytes()
        records[name] = json.loads(raw)
        provenance[name] = {"file": str(relative), "sha256": sha256(raw).hexdigest()}
    return {
        "law": "Mamenas–Visser", "schema": "oph.mv.openwave.lepton_evidence.v1",
        "summary": {"OW-08":"Open", "OW-09":"Partial on the passive daughter apparatus",
                    "OW-10":"Partial on the controlled oscillation and endpoint apparatuses",
                    "OW-11":"Partial on the charged-family guide", "OW-18":"Open",
                    "OW-24":"Partial on the passive daughter apparatus"},
        "original_receipts": provenance, "alpha": ALPHA, "test_allowance": ALLOWANCE,
        "circular_field_odd_read": circular_charge(records["returns"]),
        "hot_and_cold_parent": light_release(records["release"]),
        "distant_flavour_and_blank": tagged_flight(records["flight"]),
        "charged_endpoint_flavour": endpoint_mix(records["endpoint"]),
        "charged_recoil": inertial(records["recoil"], records["roles"]),
        "colour_pair_work_meter": pair_meter(records["pair"], records["mesons"]),
        "single_contact_weak_meter": signed_current(records["weak"]),
        "cold_middle_to_lower_and_resolved_neutral_mode": middle_decays(records["cold"]),
    }


if __name__ == "__main__":
    run_cli(__file__, run)

