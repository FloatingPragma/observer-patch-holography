"""Recount the coarse and staggered optical measurements in one clock chart."""

import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import cos, pi
from pathlib import Path


HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "cyclic_optical_recoil"
spec = spec_from_file_location("cyclic_optical_count_decoder", PRIOR / "verify.py")
old = module_from_spec(spec)
spec.loader.exec_module(old)
ARMS = {(m, direction) for m in (1, 2) for direction in (-1, 1)}
RESOLUTIONS = ("coarse", "fine")


def scaled(bounds, factor):
    return bounds[0] * factor, bounds[1] * factor


def cosine(bounds):
    assert 0 < bounds[0] <= bounds[1] < pi
    return cos(bounds[1]), cos(bounds[0])


def alias_free_conserved_momentum(decoded):
    incoming, outgoing, material = decoded["windings"]
    assert incoming - outgoing == old.K * material
    return (incoming - outgoing) * old.WAVELENGTH_UNIT


def micro_ruler(item):
    steps = item["steps"]
    assert steps == 2 * old.LENGTH
    rows = item["records"]
    assert len(rows) == 10
    assert {(r["direction"], r["elapsed"]) for r in rows} == {
        (direction, elapsed)
        for direction in (-1, 1)
        for elapsed in (1, 2, 13, 38, steps)
    }
    for row in rows:
        launch, receive = row["launch"], row["receive"]
        elapsed = row["elapsed"]
        assert type(elapsed) is int and 0 < elapsed <= steps
        assert 0 <= launch < steps and 0 <= receive < steps
        assert (launch + row["direction"] * elapsed) % steps == receive
        assert row["counts"] == old.SHOTS
    return sum(row["counts"] for row in rows)


def check_shared_markers(coarse, fine):
    by_time = {(row["direction"], row["elapsed"]): row for row in fine["records"]}
    for row in coarse["records"]:
        key = row["direction"], 2 * row["elapsed"]
        if key in by_time:
            other = by_time[key]
            assert other["launch"] == 2 * row["launch"]
            assert other["receive"] == 2 * row["receive"]
            assert other["counts"] == row["counts"]


def fine_pulses(rows, cycle):
    assert len(rows) == 4
    assert {(row["rail"], row["stroke"]) for row in rows} == {
        (r, s) for r in (0, 1) for s in (1, 2)
    }
    result = []
    for row in rows:
        rail, stroke = row["rail"], row["stroke"]
        assert row["elapsed_microticks"] == stroke
        assert row["launch"] == cycle[rail]
        counts = row["counts"]
        assert old.checked_sum(counts, 11) == old.SHOTS
        expected_index = (rail + (1 if rail == 0 else -1) * stroke) % 10
        carried = old.SHOTS - counts[0]
        assert carried > 0 and counts[expected_index + 1] == carried
        rate = (1 - 2.0**-old.CAP) ** (5 * stroke)
        old.contains(old.interval(carried / old.SHOTS, old.coverage(old.SHOTS)), rate)
        result.append((rail, stroke, row["launch"], cycle[expected_index]))
    return result


def full_recoil(arms, history, subdivisions):
    assert len(arms) == 4
    indexed = {(arm["magnitude"], arm["orientation"]): arm for arm in arms}
    assert set(indexed) == ARMS
    records = {}
    budget = 0
    for gate, arm in indexed.items():
        result, count = old.recoil_inference(
            arm, history, False, subdivisions=subdivisions
        )
        records[gate] = result
        budget += count
    return records, budget


def continuum_deficit(g, p, moving):
    return g[0] ** 2 + p**2 - moving[1] ** 2, g[1] ** 2 + p**2 - moving[0] ** 2


def optical_with_detuning(view):
    return old.add(view["optical_energy"], (-view["detuning"], view["detuning"]))


def compare_resolutions(coarse, fine, relabelled, rest):
    p_coarse = alias_free_conserved_momentum(coarse)
    p_fine = alias_free_conserved_momentum(fine)
    assert abs(p_fine - p_coarse) < old.ROUNDING
    momentum = abs(p_fine)
    assert 0 < momentum < pi

    coarse_clock = coarse["moving"]
    fine_clock = fine["moving"]
    coarse_deficit = continuum_deficit(coarse["standing"], momentum, coarse_clock)
    fine_deficit = continuum_deficit(fine["standing"], momentum, fine_clock)
    d_reduction = old.difference(coarse_deficit, fine_deficit)
    assert d_reduction[0] > 0 and fine_deficit[0] > 0
    advance = old.difference(fine_clock, coarse_clock)
    assert advance[0] > 0
    old.intersects(relabelled, coarse_clock)
    assert relabelled[1] < fine_clock[0]

    delta = old.difference(cosine(coarse_clock), cosine(fine_clock))
    lower, upper = cosine(rest)
    factor = (1 - cos(momentum)) / 2
    forecast = ((1 - upper) * factor, (1 - lower) * factor)
    assert delta[0] > 0
    old.intersects(delta, forecast)

    optical = old.difference(optical_with_detuning(fine), optical_with_detuning(coarse))
    material = old.difference(fine["material_energy"], coarse["material_energy"])
    old.intersects(optical, material)
    return {
        "signed_p": p_fine,
        "coarse_deficit": coarse_deficit,
        "fine_deficit": fine_deficit,
        "deficit_reduction": d_reduction,
        "moving_phase_increase": advance,
        "optical_only_increase": optical,
        "material_energy_increase": material,
        "cosine_decrease": delta,
        "relabelled_separation": old.difference(fine_clock, relabelled),
        "coarse_moving_phase": coarse_clock,
        "fine_moving_phase": fine_clock,
        "coarse": coarse,
        "fine": fine,
    }


def read_launch(launch, history):
    coarse, cost = full_recoil(launch["coarse"], history, 1)
    fine, added = full_recoil(launch["fine"], history, 2)
    cost += added
    moving = {"coarse": coarse, "fine": fine}
    halved_probe = old.clock(launch["half_probe"])
    probe = old.clock(launch["full_probe"])
    half_standing = old.clock(launch["half_standing"])
    assert halved_probe[0] > 0 and probe[0] > 0 and half_standing[0] > 0
    ratio = halved_probe[0] / probe[1], halved_probe[1] / probe[0]
    old.contains(ratio, 0.5)
    basis = [view["standing"] for group in moving.values() for view in group.values()]
    standing = old.common([scaled(half_standing, 2), *basis])
    by_ledger = {
        (record["magnitude"], record["orientation"]): old.clock(record["clock"])
        for record in launch["relabelled"]
    }
    assert len(launch["relabelled"]) == len(by_ledger) == 4 and set(by_ledger) == ARMS
    results = {
        gate: compare_resolutions(coarse[gate], fine[gate], by_ledger[gate], standing)
        for gate in ARMS
    }
    return {
        "probe_half_full_ratio": ratio,
        "half_standing": half_standing,
        "standing": standing,
        "transfers": results,
    }, cost + 28


def resolution_summary(values):
    names = {
        "coarse_deficit",
        "fine_deficit",
        "deficit_reduction",
        "moving_phase_increase",
        "optical_only_increase",
        "material_energy_increase",
        "cosine_decrease",
        "relabelled_separation",
        "coarse_moving_phase",
        "fine_moving_phase",
    }
    summary = {key: old.span(row[key] for row in values) for key in sorted(names)}
    summary["signed_momenta"] = sorted({row["signed_p"] for row in values})
    summary["max_detuning"] = {
        name: max(row[name]["detuning"] for row in values) for name in RESOLUTIONS
    }
    summary["optical_shift_resolved_in_every_bank"] = (
        summary["optical_only_increase"][0] > 0
    )
    return summary


def read_receipt():
    raw = gzip.decompress((HERE / "records.json.gz").read_bytes())
    data = json.loads(raw)
    expected = old.K, old.LENGTH, old.CAP, old.SHOTS, old.CLOCK_SHOTS, old.FAMILY
    actual = tuple(
        data[key] for key in ("K", "length", "cap", "shots", "clock_shots", "family")
    )
    assert actual == expected and tuple(map(tuple, data["stages"])) == old.STAGES
    assert data["seeds"] == [226789, 226801]
    assert (
        data["design_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    old_raw = gzip.decompress((PRIOR / "records.json.gz").read_bytes())
    assert data["prior_sha256"] == sha256(old_raw).hexdigest()
    old_data = json.loads(old_raw)
    for key in (
        "formation_excerpt_sha256",
        "gateway_sources_sha256",
        "earlier_exit_sha256",
    ):
        assert data[key] == old_data[key]
    prior = {tuple(row["source"]): row for row in old_data["donors"]}
    assert len(data["donors"]) == len(prior) == 2
    assert {tuple(row["source"]) for row in data["donors"]} == set(prior)
    return data, prior


def read():
    data, prior = read_receipt()
    budget = 0
    results = []
    for donor in data["donors"]:
        old_donor = prior[tuple(donor["source"])]
        for key in ("cycle", "history"):
            assert donor[key] == old_donor[key]
        assert len(donor["stations"]) == 2
        coarse_ruler = half_ruler = 0
        reads = []
        moves = None
        for station in donor["stations"]:
            coarse_ruler += old.ruler(station["ruler"])
            half_ruler += micro_ruler(station["micro_ruler"])
            check_shared_markers(station["ruler"], station["micro_ruler"])
            outcomes = fine_pulses(station["pulses"], donor["cycle"])
            if moves is not None:
                assert outcomes == moves
            moves = outcomes
            budget += (
                len(station["ruler"]["records"])
                + len(station["micro_ruler"]["records"])
                + 4
            )
            assert len(station["launches"]) == 2
            for launch in station["launches"]:
                result, cost = read_launch(launch, donor["history"])
                reads.append(result)
                budget += cost

        all_transfers = [
            (gate, record)
            for readout in reads
            for gate, record in readout["transfers"].items()
        ]
        standing = old.common(row["standing"] for row in reads)
        finite = {
            name: old.common(record[name]["finite_rest"] for _, record in all_transfers)
            for name in RESOLUTIONS
        }
        results.append(
            {
                "source": donor["source"],
                "cycle": donor["cycle"],
                "coarse_optical_ruler_starts": coarse_ruler,
                "fine_optical_ruler_starts": half_ruler,
                "fine_charge_pulse_ports": moves,
                "probe_half_full_ratio": old.span(
                    row["probe_half_full_ratio"] for row in reads
                ),
                "half_standing": old.span(row["half_standing"] for row in reads),
                "standing_in_common_clock_units": standing,
                "optical_finite_rest_in_common_clock_units": finite,
                "joint_rest_interval": old.common((standing, *finite.values())),
                "transfers": {
                    m: resolution_summary(
                        [
                            record
                            for (magnitude, _), record in all_transfers
                            if m == magnitude
                        ]
                    )
                    for m in (1, 2)
                },
            }
        )
    assert budget <= old.FAMILY
    return {"donors": results, "checked_scalar_budget": budget, "family": old.FAMILY}


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
