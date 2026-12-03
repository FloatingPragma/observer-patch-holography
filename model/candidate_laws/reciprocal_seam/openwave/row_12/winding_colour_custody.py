"""Trace independently retained adjacent colour stocks at previously verified fractional transfers."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .archived_gate_comparison import (
    ARCHIVE,
    EXPECTED_MANIFEST,
    HERE,
    RELEASE,
    RUN,
    check,
    predict_charge,
)
from .blind_winding import Chart


PROTOCOL = (
    "Visit all 21 neutral homes in neutral-reference-cuts.json at the forward stage. "
    "Visit every native neighbour of that home except the named donor, in slot order. "
    "Require reciprocal adjacency, mutual enrollment, an independently prepared single "
    "retained through primary repair, a +e/3 sharp charge on the same archived shot, and "
    "no incoming or outgoing terminal full exchange at that third-party home. Report every "
    "fractional event and every neighbour, including rejected neighbours. The material stocks "
    "compared at the forward stage are the donor's transferred single and the neighbouring "
    "observer's stationary single. These checks identify distinct origins and establish "
    "the two observers' colour-subspace membership. Infer a joint colour response only "
    "under the registered independent-reference preparation, a colour-degenerate charge "
    "herald, and a common calibrated material basis on matched copies."
)
CUTS = "7b4ca23d0f8b8244ce49d021c0a852a86fe9aa9bb59cd341fc93be45186815bd"
OUTPUT = HERE / "winding-colour-custody.json"


def trace(archive):
    cut_bytes = (HERE / "neutral-reference-cuts.json").read_bytes()
    check(sha256(cut_bytes).hexdigest() == CUTS, "Neutral-home population changed")
    cuts = json.loads(cut_bytes)
    preparation = archive / RUN
    manifest = json.loads((preparation / "manifest.json").read_bytes())
    chart = Chart(preparation, EXPECTED_MANIFEST)
    data = preparation / "material"
    count = manifest["owners"]
    summary_bytes = (data / "electric-summary.json").read_bytes()
    check(
        sha256(summary_bytes).hexdigest()
        == manifest["files"][RUN + "/material/electric-summary.json"]["sha256"],
        "Different electric preparation",
    )
    meter = json.loads(summary_bytes)
    check(
        cuts["run"] == RUN
        and cuts["release"] == RELEASE
        and cuts["native_manifest_sha256"] == EXPECTED_MANIFEST
        and cuts["original_electric_sha256"] == meter["electric_sha256"]
        and cuts["original_shot"] == meter["shot"],
        "Different shot or run",
    )
    calibration = meter["charge_thirds"]
    check(calibration == [0, 1, 1, 1, 0, -3, -3], "Different single-stock calibration")

    def raw(name, dtype, width):
        path = data / name
        desc = manifest["files"][RUN + "/material/" + name]
        check(
            path.stat().st_size
            == desc["bytes"]
            == count * np.dtype(dtype).itemsize * width,
            "Bad array layout",
        )
        return np.memmap(path, mode="r", dtype=dtype, shape=(count, width))

    rows = raw("rows.u8", "u1", 48)
    electric = raw("electric.i8", "i1", 8)
    ports = raw("ports.u8", "u1", 3)
    keys = chart.arrays["keys.u64"][:, 0]

    def admissions(owner):
        own = rows[owner]
        source = int(own[23]) if own[22] == 1 else None
        inbound = [s for s, value in enumerate(own[37:40]) if value != 255]
        exclusive = inbound if source is None else [source, *inbound]
        check(
            len(exclusive) <= 1
            and int(electric[owner, 7]) == (exclusive[0] if exclusive else -128),
            "Terminal custody disagrees across material and electric cohorts",
        )
        return source, inbound

    receipts = []
    total_neighbours = 0
    failure_counts = Counter()
    for case in cuts["cases"]:
        home, donor = case["neutral_home"], case["one_third_donor"]
        s_home, s_donor = int(electric[home, 7]), int(electric[donor, 7])
        check(chart.follow(home, s_home) == (donor, s_donor), "Bad booked partner")
        check(
            tuple(map(int, rows[home, :3]))
            == tuple(map(int, rows[donor, :3]))
            == (1, 1, 1),
            "Source custody changed",
        )
        for owner, expected_charge in ((home, 0), (donor, 1)):
            admissions(owner)
            check(
                predict_charge(
                    int(keys[owner]), calibration, meter["seed"], meter["shot"]
                )
                == expected_charge
                and tuple(map(int, electric[owner, 5:7]))
                == (expected_charge, expected_charge),
                "Wrong initial stock",
            )
        change = [int(electric[home, k]) - int(electric[home, s_home]) for k in (3, 4)]
        check(
            change == [1, 0] and case["inferred_forward_home_charge_thirds"] == 1,
            "Wrong fractional event",
        )
        neighbours = []
        for slot in range(3):
            third, back = chart.follow(home, slot)
            if third == donor:
                continue
            total_neighbours += 1
            exclusive_source, inbound = admissions(third)
            mutual = bool(
                int(rows[home, 7]) & (1 << slot) and int(rows[third, 7]) & (1 << back)
            )
            a, b = int(rows[home, 4 + slot]), int(rows[third, 4 + back])
            check(
                (a >> 4) == (b >> 4)
                and (a & 3) == (b >> 2 & 3)
                and (b & 3) == (a >> 2 & 3)
                and mutual == ((a >> 4) != 3),
                "Adjacent observers disagree",
            )
            retained = tuple(map(int, rows[third, :3])) == (1, 1, 1)
            q0, q1 = map(int, electric[third, 5:7])
            if retained:
                check(
                    q0
                    == q1
                    == predict_charge(
                        int(keys[third]), calibration, meter["seed"], meter["shot"]
                    ),
                    "Prepared third-party charge differs",
                )
            stationary = exclusive_source is None and not inbound
            tests = dict(
                mutually_enrolled=mutual,
                retained_original_single=retained,
                initial_and_settled_colour=q0 == q1 == 1,
                stationary=stationary,
            )
            failure_counts.update(key for key, passed in tests.items() if not passed)
            neighbours.append(
                dict(
                    owner=third,
                    key_offset=int(keys[third]),
                    home_slot=slot,
                    peer_slot=back,
                    home_mouth=int(ports[home, slot]),
                    peer_mouth=int(ports[third, back]),
                    primary_receipts=[a, b],
                    custody_fields=list(map(int, rows[third, :3])),
                    own_terminal_booking_slot=exclusive_source,
                    incoming_terminal_slots=inbound,
                    before_and_after_primary_charge_thirds=[q0, q1],
                    tests=tests,
                    passed=all(tests.values()),
                )
            )
        check(
            len(neighbours) == 2,
            "Not all independent neighbour opportunities were traced",
        )
        selected = [w["owner"] for w in neighbours if w["passed"]]
        receipts.append(
            dict(
                home=home,
                donor=donor,
                home_key_offset=int(keys[home]),
                donor_key_offset=int(keys[donor]),
                booked_home_and_donor_slots=[s_home, s_donor],
                booked_home_and_donor_mouths=[
                    int(ports[home, s_home]),
                    int(ports[donor, s_donor]),
                ],
                forward_and_inverse_home_charge_change_thirds=change,
                neighbours=neighbours,
                passing_adjacent_owners=selected,
            )
        )
    check(
        len(receipts) == len({w["home"] for w in receipts}) == 21,
        "Neutral-home window changed",
    )
    sizes = Counter(len(w["passing_adjacent_owners"]) for w in receipts)
    selections = [
        (w["home"], w["donor"], third)
        for w in receipts
        for third in w["passing_adjacent_owners"]
    ]
    return dict(
        schema="oph.ow12.winding-colour-custody.v1",
        release=RELEASE,
        run=RUN,
        native_manifest_sha256=EXPECTED_MANIFEST,
        neutral_cut_receipt_sha256=CUTS,
        original_electric_sha256=meter["electric_sha256"],
        original_shot=meter["shot"],
        original_window_start=cuts["window_start"],
        original_window_size=cuts["window_size"],
        protocol=PROTOCOL,
        protocol_sha256=sha256(PROTOCOL.encode()).hexdigest(),
        total_events=len(receipts),
        adjacent_opportunities=total_neighbours,
        events_with_stationary_colour=sum(n for k, n in sizes.items() if k),
        number_of_passing_neighbours_per_event={k: sizes[k] for k in (0, 1, 2)},
        custody_triples=len(selections),
        distinct_stationary_stocks=len({t for _, _, t in selections}),
        failed_conditions_at_adjacent_opportunities=dict(failure_counts),
        cases=receipts,
        conditional_colour_prediction=dict(
            hypotheses=[
                "one independent five-level held reference at each original stock",
                "sharp +e/3 herald on both stocks without resolving internal colour",
                "term-preserving transferred stock and stationary spectator",
                "common calibrated colour frames at the two observing owners",
            ],
            compared_origins="Transferred donor single and stationary independent neighbour single",
            reduced_colour_density="I3/3 tensor I3/3",
            antisymmetric_weight="1/3",
            symmetric_weight="2/3",
            common_basis_coincidence_probability="1/3",
            status="Finite prediction conditional on the registered preparation. The original archive contains no joint colour clicks on these pairs.",
        ),
        scope="This native forward-stage custody census identifies distinguishable stocks and adjacent observers at a measured winding. The two stocks originated at different homes. Adjacency, mutual enrollment and colour membership allow a comparison; they do not establish a common pair birth or binding.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    outcome = trace(args.archive)
    encoded = json.dumps(outcome, indent=2) + "\n"
    if args.verify:
        check(encoded == OUTPUT.read_text(), "Winding colour custody receipt changed")
    else:
        OUTPUT.write_text(encoded)
    print(
        outcome["adjacent_opportunities"],
        "neighbours,",
        outcome["events_with_stationary_colour"],
        "fractional events with a stationary colour,",
        outcome["custody_triples"],
        "forward-stage comparisons",
    )
