"""Reconstruct the balanced reservoir controls from the three commissioned native tours."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import log
from pathlib import Path

from ...guard_reconstruction import reservoir
from ...guard_reconstruction import sphere_transfer as st

HERE = Path(__file__).resolve().parent
INPUT = HERE.parents[1] / "guard_reconstruction"
JOINT_SHA = "031876f0fbf03c0c35f907522b3222fe52149ee6c5e878c064d12ccfae06c439"
TRANSFER_SHA = "188dde7d18a526841930233a12b2dbe365e958ec61564c894677d8b9fa7bfb4d"


def pinned(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Changed comparison {path}")
    return json.loads(raw)


def location(wave):
    """Vacancy-location register from the sharp stock readings on each Born branch."""
    readings = {}
    for (stocks, _, _), amp in wave.items():
        (vacant,) = [u for u, stock in stocks if stock == 0]
        readings[vacant] = readings.get(vacant, 0) + amp**2
    return readings


def arm_records(at, info, expected):
    guard = info["roles"][2]
    schedule = st.booking(info["roles"])
    donors = info["charge_matched_reference"]["positive_charge_owners"]
    final = None
    records = []
    for arm in expected:
        path = arm["route"]
        donor = arm["reservoir"]
        ends = list(zip(path, path[1:]))
        assert path[0] == guard and path[-1] == donor
        assert all(b in at(a) and a in at(b) for a, b in ends)
        degree = len(at(donor))
        assert degree == arm["reservoir_degree"]
        initial = reservoir.opening(schedule, donors, at, (0, 0), donor)
        wave = initial
        for stroke in [*ends, *reversed(ends[:-1])]:
            wave = reservoir.stroke(wave, stroke, reservoir.exchange)
        assert (location(initial), location(wave)) == ({donor: 1}, {guard: 1})
        if final is None:
            final = wave
        assert final == wave
        before, after = (reservoir.energy(w, at) for w in (initial, wave))
        terms = {k: after[k] - before[k] for k in before}
        assert terms == {k: Q(v) for k, v in arm["energy_changes"].items()}
        assert sum(terms.values()) == sum(map(Q, arm["signed_work_by_stroke"]))
        records.append(
            dict(
                reservoir=donor, degree=degree, **{k: str(x) for k, x in terms.items()}
            )
        )
    return dict(guard=guard, common_final_vacancy=guard, arms=records)


def mixture(records, weights):
    if sum(weights) != 1:
        raise ValueError("Unnormalized arm probabilities")
    endpoints = {}
    for sector in ("load", "exchange", "electric"):
        endpoints[sector] = sum(
            w * Q(rec[sector]) for w, rec in zip(weights, records, strict=True)
        )
    assert endpoints == {"load": Q(8, 17), "exchange": Q(-8, 17), "electric": 0}
    # Explicit numerical reconstruction of two separate diagnostic settings
    # on identically prepared copies. The gain dial is not a physical strain.
    dial = [
        sum(
            w * (x * Q(rec["load"]) + y * Q(rec["exchange"]))
            for w, rec in zip(weights, records, strict=True)
        )
        for x, y in ((1, 1), (Q(9, 8), 1), (1, Q(9, 8)), (Q(9, 8), Q(9, 8)))
    ]
    assert dial == [0, Q(1, 17), Q(-1, 17), 0]
    # The controller keeps its arm tag in the blank and the changed preparation.
    # Initially the three addresses distinguish the arms. After the tour only
    # the common guard is vacant.
    entropy = -sum(float(w) * log(float(w)) for w in weights if w)
    return dict(
        weights=list(map(str, weights)),
        terms={k: str(v) for k, v in endpoints.items()},
        material_work=str(sum(endpoints.values())),
        material_dial_readings=list(map(str, dial)),
        vacancy_entropy_before_nats=round(entropy, 12),
        vacancy_entropy_after_nats=0,
        arm_and_vacancy_joint_entropy_change_nats=0,
    )


def run(archive):
    old = pinned(INPUT / "joint-exterior.json", JOINT_SHA)
    transfer = pinned(INPUT / "sphere-transfer.json", TRANSFER_SHA)
    panels = {}
    for name in ("level2", "level202-r3000", "level202-r7904"):
        if name == "level2":
            _, row = st.small_rows(archive, name)
            info = next(
                s
                for s in transfer["small_spheres"][name]["sources"]
                if s["roles"][2] == 304
            )
            ref = old[name]
        else:
            cut = int(name.split("-r")[1])
            row = st.mounted_rows(archive, cut)
            info, ref = transfer["level202"], old["level202"]
        panel = arm_records(st.services(row), info, ref["material"]["reservoirs"])
        panels[name] = panel
    assert panels["level202-r3000"] == panels["level202-r7904"]
    weights = [(Q(0), Q(1, 17), Q(16, 17)), (Q(1, 34), Q(0), Q(33, 34))]
    results = [mixture(panels["level2"]["arms"], w) for w in weights]
    for name in panels:
        assert [mixture(panels[name]["arms"], w) for w in weights] == results
    midpoint = (Q(1, 68), Q(2, 68), Q(65, 68))
    direction = (1, -2, 1)
    near = [
        mixture(
            panels["level2"]["arms"],
            [p + t * d for p, d in zip(midpoint, direction, strict=True)],
        )
        for t in (Q(-1, 136), Q(1, 136))
    ]
    assert (
        near[0]["vacancy_entropy_before_nats"] > near[1]["vacancy_entropy_before_nats"]
    )
    odds = midpoint[1] ** 2 / (midpoint[0] * midpoint[2])
    assert odds == Q(4, 65)
    return dict(
        release=old["release"],
        manifests=old["manifests"],
        preparation_sha256=TRANSFER_SHA,
        original_arms_sha256=JOINT_SHA,
        panels=panels,
        balanced_mixtures=results,
        interior_entropy_test=dict(
            midpoint=list(map(str, midpoint)),
            direction=list(direction),
            material_work_slope=0,
            initial_vacancy_entropy_slope_log_argument=str(odds),
            neighbouring_ensembles=near,
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=st.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    receipt = HERE / "result.json"
    if args.write:
        receipt.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(receipt.read_text()):
        raise SystemExit("Different source comparison.")
    print(
        "Verified both energy-neutral mixtures, retained controller tags and three gateway preparations."
    )
