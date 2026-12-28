"""Project measured cuts and the conditional clock comparison into the Collider player."""


def card(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def replay(report, flat):
    main = report["interlaced"]["withheld"]["equalCycleWithExtra"]["selected"]
    assert main["stations"] == [10, 42, 25]
    outer, reverse = main["enclosures"]
    first, b, c, last = reverse["events"]
    af, bf, cf, al = outer["events"]
    tick0, tick1 = main["extra"]
    d = report["completeClockDiamond"]["funded"]
    witness = flat["arms"]["funded"]["nullTransfers"]
    deficits = witness["localDeficits"]
    prefix = report["interlaced"]["mixed"]["equalCycleWithExtra"]["selected"]
    assert prefix["stations"] == [72, 103, 105]
    held = report["arms"]["funded"]
    mixed = report["arms"]["mixed"]
    return dict(
        id="flight-geometry",
        title="Can both moving stations be ideal free clocks?",
        rows=["OW-03", "OW-04", "OW-26", "OW-27", "OW-30"],
        preparation="Follow the same singly identifiable released unit in the bounded Level 202 grant-15 records. Compare the withheld source, the reserve at 19 and the grant-at-8 mixing control. Use only local credits and matched tickets.",
        scope="The interlaced readings rule out two simultaneously proper-time-maximizing stations with any two fixed clock rates on these windows. The outcome leaves accelerated detectors, varying clocks, timelike bodies and relayed signals available. A physical mass, curvature or quantum phase requires other measurements.",
        frames=[
            card(
                "Station 42 brackets a full tick at 10",
                "The original is received at 42, then twice at 10, then again at 42.",
                "Stations 42 and 10",
                f"42 credits {first['credit']}→{last['credit']} · 10 credits {b['credit']}→{c['credit']}",
                "If 42 ages as much as every causal path joining these two receptions, its elapsed proper time must cover the tick at 10.",
                [
                    ("42 first / last payments", f"{first['leg']}, {last['leg']}"),
                    ("10 first / last payments", f"{b['leg']}, {c['leg']}"),
                ],
            ),
            card(
                "Station 10 brackets two clocks",
                "The original revisits 42 and then 25 before returning to 10. The two inner clock intervals are disjoint.",
                "Stations 10, 42 and 25",
                f"10 credits {af['credit']}→{al['credit']} · 42 {bf['credit']}→{cf['credit']} · 25 {tick0['credit']}→{tick1['credit']}",
                "A maximizing 10 would have to allow the tick at 42 plus a positive elapsed time at 25. Combining both tests rules out constant rates for two simultaneously maximizing stations.",
                [
                    ("42 payments", f"{bf['leg']}, {cf['leg']}"),
                    ("25 payments", f"{tick0['leg']}, {tick1['leg']}"),
                    ("10 payments", f"{af['leg']}, {al['leg']}"),
                ],
            ),
            card(
                "Retest the same ticket identities",
                "The local reserve is now funded at 19. The additional signal reaches Ada before the original returns.",
                "Stations 10, 42, 25 and 0",
                f"Ada's original returns at credit {d['AdaReturn']['credit']}",
                "Every receipt and credit of the three-clock test matches the withheld preparation. Changing Ada’s own return count preserves this result.",
                [
                    ("Objects followed", "One identified original"),
                    ("Last payment in clock test", al["leg"]),
                    (
                        "Ada’s return without reserve",
                        report["completeClockDiamond"]["withheld"]["AdaReturn"][
                            "credit"
                        ],
                    ),
                ],
            ),
            card(
                "Check the earlier part that survives mixing",
                "A second unit at 8 ends unique attribution of later payments. The earlier receipts still identify the original.",
                "Stations 72, 103 and 105",
                "72 credits 1740–1742 · 103 credits 1662–1664 · 105 credits 1781–1782",
                "One tick at 72 encloses one at each of 103 and 105. A subsequent tick at 103 encloses one at 72. The same obstruction is already present before the trigger.",
                [
                    ("Earlier legs", "566–587"),
                    ("Last identified payment", mixed["identifiedReceipts"]),
                ],
            ),
            card(
                "Count separated returns over the intact flight",
                "Each repeated receipt at a timelike station gives endpoints that an achronal light ray cannot join on one uninterrupted segment.",
                "749 receiving stations on each intact flight",
                f"{held['identifiedReceipts']} matched original receipts",
                "If the trace consists of consecutive achronal pieces, with isolated breaks, 343 interior cuts are required. One common unit of proper time per receipt gives the separate duration bound.",
                [
                    ("Same-station pairs", held["allSameStationPairs"]),
                    ("Required interruptions", held["minInterruptions"]),
                    ("Conditional complete-tick lower bound", d["fullClockEdgeLower"]),
                ],
            ),
            card(
                "Reconstruct the clocks in flat spacetime",
                "Use the same paid endpoints. Between consecutive local events each fitted station travels out and back in its own transverse direction, accumulating its calibrated proper time.",
                "Stations 42, 10 and 25 on the funded return",
                "42 credits 1968→1969 · 10 credits 1968→1969 · 25 credits 1961→1962",
                "The explicit flat paths account for the clock inequality while preserving every measured precedence and incomparability. Their large differences from maximal aging are properties of this reconstruction.",
                [
                    ("Funded incomparable pairs", witness["incomparablePairs"]),
                    (
                        "42 fitted aging deficit",
                        f"{deficits['2006-2018']['deficitApprox']:g}",
                    ),
                    (
                        "10 fitted aging deficit",
                        f"{deficits['2016-2024']['deficitApprox']:g}",
                    ),
                    ("Intervals following the holder", witness["custodySegments"]),
                ],
            ),
        ],
    )
