"""Independent optical readout at 57, reciprocal products and frame controls."""

import argparse
from fractions import Fraction as Q
from itertools import combinations
import json

import numpy as np

from ...experiments.star_source import chart as local
from ...row_26.operational_coarea.consensus_code import instrument
from ...row_29.forced_step.forced_step import sphere_chart
from .star_response import HERE, require
from .screen_fraction import ARCHIVE, CENTER


def pulse(chart, source):
    """One step at h=1/3 with zero initial magnetic field and a closed launch."""
    E = chart.circuit({source: 1})
    require(all(q == 0 for q in chart.divergence(E).values()), "Charged launch")
    B = {
        j: -sum(E[i] * s for i, s in rim.items()) / (3 * chart.areas[j])
        for j, rim in enumerate(chart.curl)
    }
    shift = chart.circuit(B)
    arrived = [v + w / 3 for v, w in zip(E, shift, strict=True)]
    require(
        all(q == 0 for q in chart.divergence(arrived).values()), "Field charge changed"
    )
    return E, arrived


def incident(chart, owner, members, field):
    return [
        chart.reading(field, x, owner)
        if tuple(sorted((x, owner))) in chart.index
        else Q(0)
        for x in members
    ]


def minors(a, b):
    return [a[i] * b[j] - a[j] * b[i] for i, j in combinations(range(3), 2)]


def incidence(wiring):
    marks, evidence = {}, []
    for missing in (57, 58, 56):
        arm = instrument.enroll(wiring, CENTER, missing)
        chart = sphere_chart(
            "Level 1", "paired aperture", arm["peers"], arm["back"], arm["enrolled"]
        )
        rows = {}
        # The launched signed circulations stay identical at all three settings.
        for j in (18, 22, 13):
            E, arrived = pulse(chart, j)
            marker = [(a, b, int(E[i])) for i, (a, b) in enumerate(chart.seams) if E[i]]
            require(marks.setdefault(j, marker) == marker, "Mask-dependent launch")
            t = E if j == 18 else [18 * x for x in arrived]
            rows[j] = [
                incident(chart, 57, (59, 77, 54), t),
                incident(chart, 59, (57, 58, 56), t),
            ]
        for source, receiver in ((22, (40, 56)), (13, (41, 58))):
            # Compare the area at 57 to the independent exterior receiver.
            E, arrived = pulse(chart, source)
            require(chart.reading(E, *receiver) == 0, "Overlapping launch")
            response = abs(18 * chart.reading(arrived, *receiver))
            require(response in (1, 2), "Unresolved area")
            external_area = 2 / response
            product = minors(rows[18][0], rows[source][0])
            require(all(abs(d) + 1 == external_area for d in product), "Areas disagree")
            require(
                minors(rows[18][1], rows[source][1]) == [0, 0, 0],
                "Unexpected central rank",
            )
            require(rows[source][0] == rows[22][0], "Held contrast changed")
        evidence.append(
            dict(
                closed=missing,
                at_launch=list(map(str, rows[18][0])),
                after_step_times_18=list(map(str, rows[22][0])),
                minors=list(map(str, product)),
                area_in_hexagons=int(external_area),
            )
        )
    return evidence


def directions(wiring):
    # The regular chart geometry is tested separately from the field response.
    patch = local.flat_patch(wiring["peers"], wiring["back"], 59, 2)
    a = np.array(
        [local.xy(np.subtract(patch[57], patch[k])) for k in (59, 77, 54)]
    ) * np.sqrt(3)
    np.testing.assert_allclose(a @ a.T, 1.5 * np.eye(3) - 0.5, atol=1e-12)
    # Lift the local plane by a normal solely for testing the proposed three-axis decoder.
    bearing = np.array([-a[0, 1], a[0, 0]])
    return np.column_stack([a @ a[0], a @ bearing, np.zeros(3)])


def projection(arms, beta):
    gamma2 = 1 / (1 - beta @ beta)
    results = []
    # Incoming and whole-frame reversed readings have opposite linear terms.
    for polarity in (-1, 1):
        rates = np.sqrt(gamma2) * (1 + polarity * (arms @ beta))
        results.append(
            np.array([rates[i] * rates[j] for i, j in combinations(range(3), 2)])
        )
    mixed = np.array(results).mean(axis=0)
    return {
        "radial_pair": float(mixed[:2].mean()),
        "outer_pair": float(mixed[2]),
        "all_pairs": float(mixed.mean()),
        "single_sense": float(results[1][:2].mean()),
        "signed_pilot_normalized": 1.0,
    }


def run():
    w, _ = instrument.release(1, CENTER, ARCHIVE)
    columns = incidence(w)
    arms = directions(w)
    tests = []
    for speed in (3 / 5, 4 / 5):
        gamma2 = 1 / (1 - speed**2)
        frame = {}
        for j, label in enumerate(("radial", "in_plane", "normal")):
            beta = np.eye(3)[j] * speed
            value = projection(arms, beta)
            frame[label] = {k: (v - gamma2) / (gamma2 - 1) for k, v in value.items()}
            require(
                abs(frame[label]["radial_pair"] + (0.5 if j == 0 else 0)) < 1e-10,
                "Stress mismatch",
            )
        for a in np.linspace(0, 2 * np.pi, 31):
            beta = speed * np.array(
                [np.cos(a), np.sin(a) / np.sqrt(2), np.sin(a) / np.sqrt(2)]
            )
            measured = projection(arms, beta)["radial_pair"]
            require(
                abs(measured - gamma2 * (1 - beta[0] ** 2 / 2)) < 1e-10,
                "Mixed-frame stress mismatch",
            )
        tests.append(dict(speed=speed, pressure_to_rest=frame))
    return dict(
        manifest_sha256=instrument.run.MANIFESTS[1],
        journal_sha256=instrument.JOURNALS[1],
        launches=[18, 22, 13],
        seams_to_57_from=[59, 77, 54],
        readings=columns,
        # The last step assumes physical directional rates, not measured boosts.
        rate_hypothesis=[
            dict(
                speed=r["speed"],
                pressure_to_rest={
                    label: {
                        k: float(f"{v:.10g}") if abs(v) > 1e-11 else 0.0
                        for k, v in values.items()
                    }
                    for label, values in r["pressure_to_rest"].items()
                },
            )
            for r in tests
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(
            data == (HERE / "aperture-wedge.json").read_text(),
            "Changed reciprocal products",
        )
        print(
            "Verified both independent optical determinants and the conditional frame test"
        )
    else:
        print(data, end="")
