"""Project the measured clock group and the independently modeled optical readings."""


def frame(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def replay(result):
    demo = result["hypotheticalLocalOpticsOnFlatModels"]["funded/timelikeTransfers"][0]
    assert demo["station"] == 34
    a, b = demo["outerReceipts"]
    limits = result["limits"]
    control = result["opticalControls"]
    assert (
        control["changedOneBearingRejected"]
        and float(control["independentEmitterDriftColourGamma"]) == 1
    )
    return dict(
        id="flight-kinematics",
        title="Can local bearings test the motion inferred from a clock?",
        rows=["OW-21", "OW-27"],
        preparation="Trace the same funded unit between repeated native receipts. Each of twelve stations encloses four other recorded ticks within one of its own. Attach a prospective four-direction sky reader to explicit flat comparison paths.",
        scope="The native books identify the meetings. The velocity bound requires a common 3+1 Minkowski chart and separately steady proper time per local receipt. The four-beam angles are computed on comparison paths. The native run has no independent four-bearing instrument or gravitational clock calibration.",
        frames=[
            frame(
                "Trace one of the twelve clocks",
                "The original is received twice at station 34, and on its intervening flight visits four enrolled stations for complete local ticks.",
                "Station 34, with stations 82, 283, 338 and 1277",
                f"34 credits {a['credit']}→{b['credit']} · entries {a['entry']}→{b['entry']}",
                "A single tick at 34 encloses four successive tick intervals. Both matched tickets and the four intervals recur in all three recorded preparations.",
                [
                    ("Opening ticket", f"{a['issuer']}, {a['side']}, {a['ordinal']}"),
                    ("Closing ticket", f"{b['issuer']}, {b['side']}, {b['ordinal']}"),
                    ("Original receipt numbers", f"{a['leg']}–{b['leg']}"),
                ],
            ),
            frame(
                "Compare twelve independent rates",
                "Each of the twelve stations has an enclosing tick and all four of its inner ticks belong to the same group.",
                "The twelve receiving stations",
                "36 distinct local receipt stamps, before mixing at payment 1976",
                "If each keeps its own constant proper period, the shortest-period station encloses at least four of its own periods in a causal comparison path. Its identity can remain unknown.",
                [
                    ("Stations", len(result["stations"])),
                    ("Matched receipts", result["matchedNativeReceipts"]),
                    ("Minimum chord / own duration", limits["endpointRatio"]),
                ],
            ),
            frame(
                "Predict a relative motion reading",
                "In one common 3+1 Minkowski chart the recorded time comparison bounds how far apart two of that station's velocities must be.",
                "At least one station in the enrolled group",
                "Two as-yet unlocalized instants of its single outer interval",
                "The largest relative Lorentz factor must reach 21, or approach it as a supremum. This predicts a dimensionless kinetic-energy comparison for an independent local instrument.",
                [
                    (
                        "Relative Lorentz factor",
                        limits["minimumEssentialSupRelativeGamma"],
                    ),
                    (
                        "Kinetic / rest-energy floor",
                        limits["minimumRelativeKineticOverRest"],
                    ),
                    ("Proper-time pair mean floor", limits["minimumMeanRelativeGamma"]),
                ],
            ),
            frame(
                "Read two four-direction skies",
                "Place four stable, independent directions at infinity in the funded flat comparison. Compute the six inter-source angles at each of two appointments.",
                "Station 34 in the explicit flat fit",
                f"Two modeled velocity pieces between local credits {a['credit']} and {b['credit']}",
                "The two angular skies recover the fitted velocity change. Other flat trajectories can give different readings. These optical appointments are model outputs.",
                [
                    ("Local viewing directions", 4),
                    ("Angle pairs per appointment", 6),
                    ("34 fitted turn γ", demo["exampleLastTurnGamma"]),
                ],
            ),
            frame(
                "Change the source controls",
                "Change the four source colours independently with their bearings fixed. In another control redirect the whole sky at a stationary receiver.",
                "Prospective local four-beam instrument",
                "Two comparison appointments in each optical control",
                "Colour drift spoils the colour-only inference but preserves the angular answer. A coherent change in the sources' directions can mimic receiver motion in both instruments.",
                [
                    ("True γ with colour drift", "21"),
                    ("Angular answer", "21"),
                    ("Colour answer", "1"),
                    ("Moving-sky sham, actual / apparent γ", "1 / 21"),
                ],
            ),
        ],
    )
