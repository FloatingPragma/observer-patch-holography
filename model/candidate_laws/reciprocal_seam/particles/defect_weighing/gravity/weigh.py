"""Weigh the registered dust source independently by interior and exterior records."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import importlib.util
import json
from pathlib import Path

from mpmath import iv

HERE = Path(__file__).resolve().parent
REPO = next(p for p in HERE.parents if (p / "model/executable_model").is_dir())
ROOT = REPO.parent
PAPER = ROOT / "cqg-paper/research/hostile_response/source_geometry/check.py"
RER = REPO / "model/candidate_laws/reciprocal_seam/openwave"
spec = importlib.util.spec_from_file_location("cqg_source_check", PAPER)
source = importlib.util.module_from_spec(spec)
spec.loader.exec_module(source)
number, rounded, bounds = source.number, source.rounded, source.bounds


def intersect(intervals):
    low = max(i.a for i in intervals)
    high = min(i.b for i in intervals)
    if low > high:
        raise ValueError("Disjoint readings")
    return iv.mpf([low, high])


def compact(z, q):
    return (1 - z**2) / (2 * (1 - q * z**2))


def exterior(sides):
    # Inputs use the surveyed radii, local clock intervals and receiver bearings.
    # The two inversions use separate detector columns and retain their own bounds.
    forward, reverse = sides["forward"], sides["reverse"]
    inner, outer = map(Q, forward["radii"])
    assert reverse["radii"] == [outer, inner] and (inner, outer) == (8, 12)
    q = number(inner / outer)
    rates = []
    for record in (forward, reverse):
        spans = []
        for label in ("emitted_bins", "received_bins"):
            a, b = record[label]
            spans.append(iv.mpf([b - a - 2, b - a + 2]))
        rates.append(spans[0] / spans[1])
    z_clock = intersect([rates[0], 1 / rates[1]])
    # Each bearing allows 1e-8 radians for the ray integration and rounding.
    angle = iv.mpf(["-1e-8", "1e-8"])
    inner_sine = iv.sin(number(str(reverse["receiver_bearing_radians"])) + angle)
    outer_sine = iv.sin(number(str(forward["receiver_bearing_radians"])) + angle)
    z_bearing = q * inner_sine / outer_sine
    return (number(inner) * compact(z_clock, q), number(inner) * compact(z_bearing, q))


def interior(raw):
    # No source weights, release input or stored tensor are used by this inverse.
    unit = Q(raw["clock_unit"])
    A, B, C = source.polynomial(raw)
    shell_lengths = []
    for row in raw["events"]:
        t = rounded(row[0], unit)
        scale = A + t * (B + C * t)
        slope = B + 2 * C * t
        r1, r2 = (rounded(n, unit) for n in row[4:6])
        assert 0 in scale - 4 * r1 and 0 in scale - 2 * r2
        shell_lengths.append((r2**3 - r1**3) * slope**2 / (2 * scale**4))
    # The surveyed homogeneous shell spans [1/4,1/2] of the outer radius.
    return intersect(shell_lengths), len(shell_lengths)


def checked_native_tags():
    entropy = json.loads((HERE.parent / "entropy/result.json").read_bytes())
    rim_source = (
        ROOT
        / "large-defect-collider/docs/LSS/data/excitations/level202-r7904-quark-rims.json"
    )
    joint_source = RER / "row_26/guard_reconstruction/joint-exterior.json"
    native = json.loads(joint_source.read_bytes())["level202"]
    rim = json.loads(rim_source.read_bytes())
    archive = (
        Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
        / rim["release"]
        / "observations"
        / rim["run"]
        / "manifest.json"
    )
    assert sha256(archive.read_bytes()).hexdigest() == rim["native_manifest_sha256"]
    negative_owners = [entropy["source"][0], entropy["second"][0]]
    assert set(negative_owners).isdisjoint(native["owners"])
    optics = native["optics"]
    bounds_of_control = [
        [r["receiver_updates_per_sender_update_between_marks"], r["deliberate_wait"]]
        for r in optics["receivers"]
    ]
    assert optics["matched_branch_pairs"] == 64 and len(bounds_of_control) == 3
    assert all(rate == 1 and wait > 1 for rate, wait in bounds_of_control)
    return {
        "selected_lower_birth_owners": negative_owners,
        "r3000_manifest_sha256": entropy["manifest_sha256"],
        "rim_component": rim["representative"]["component_id"],
        "r7904_manifest_sha256": rim["native_manifest_sha256"],
        "guard_optics_source_owners": native["owners"],
        "guard_receipt_sha256": sha256(joint_source.read_bytes()).hexdigest(),
        "matched_guard_branch_pairs": optics["matched_branch_pairs"],
        "guard_rate_and_measured_deliberate_wait": bounds_of_control,
        "rim_receipt_sha256": sha256(rim_source.read_bytes()).hexdigest(),
        "rim_scope": rim["interpretation"],
    }


def run():
    iv.dps = 60
    data = json.loads(source.source("null_beam.json.gz"))
    beacons = json.loads(source.source("dust-clocks.json.gz"))
    # The only mass standard admitted by calibration is the separately counted ordinary arm.
    ordinary = Q(1, 3)
    gain = intersect(
        [
            source.ordinary_gain(row, ordinary)
            for row in data["ordinary_release"].values()
        ]
    )
    shell_fraction = number(Q(7, 64))
    estimate, arms = {}, {}
    for arm, series in data["stocks"].items():
        measures = [interior(series[str(n)]["acquisition"]) for n in (32, 64, 128)]
        mu_shell = intersect([p[0] for p in measures])
        mu = mu_shell / shell_fraction
        estimate[arm] = mu / gain
        out = {
            "events": sum(n for _, n in measures),
            "interior_mass_length": bounds(mu),
            "interior_shell_mass": bounds(mu_shell / gain),
            "interior_source_mass": bounds(mu / gain),
        }
        if arm in beacons["readings"]:
            clock, bearing = exterior(beacons["readings"][arm]["unequal"])
            joint = intersect([mu, clock, bearing])
            out.update(
                exterior_clock_mass=bounds(clock / gain),
                exterior_bearing_mass=bounds(bearing / gain),
                joint_mass_length=bounds(joint),
            )
        arms[arm] = out
    # Reveal the held ticket strengths only after recovering the masses from the geometry.
    tickets = source.source_masses()
    for arm in ("blank", "ordinary", "held"):
        assert number(tickets[arm]) in estimate[arm]
    collar = number(tickets["held"] - tickets["ordinary"])
    efficiency = {
        k: (v - estimate["ordinary"]) / collar
        for k, v in estimate.items()
        if k in ("held", "half_collar_force", "blind_collar_work")
    }
    assert 1 in efficiency["held"] and number(Q(1, 2)) not in efficiency["held"]
    assert (
        number(Q(1, 2)) in efficiency["half_collar_force"]
        and 1 not in efficiency["half_collar_force"]
    )
    assert (
        1 in efficiency["blind_collar_work"]
        and 0 not in efficiency["blind_collar_work"]
    )
    assert number(tickets["ordinary"]) not in estimate["blind_collar_work"]
    return dict(
        calibration_gain=bounds(gain),
        ordinary_mass_standard=str(ordinary),
        counted_mass_standards={k: str(v) for k, v in tickets.items()},
        source_hashes={k: v for k, v in source.HASHES.items() if k.endswith(".gz")},
        arms=arms,
        collar_fraction_of_ordinary_coupling={
            k: bounds(v) for k, v in efficiency.items()
        },
        native_tag_check=checked_native_tags(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    target = HERE / "result.json"
    if args.verify:
        assert target.read_text() == result
    else:
        target.write_text(result)
    print("Verified calibrated source masses from shell, clock and bearing records.")
