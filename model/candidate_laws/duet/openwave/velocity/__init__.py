"""Direction, travel and local time in Duet."""


def checks():
    from . import axial, heading, residual

    free = heading.verify()["pooled"]
    assert free["launches"] == 336 and free["live_ticks"] == 64792
    assert (free["veto"]["joint_returns"], free["veto"]["vetoes"]) == (7060, 82)
    assert free["arrivals"]["paid"]["intact"] == heading.score(0, 925)
    trips = axial.verify()
    means = residual.verify()
    assert len(trips) == len(means) == 8
    for a, r in zip(trips, means, strict=True):
        assert (a["sign"], a["control"], a["trip"]) == (
            r["sign"],
            r["reference"],
            r["trip"],
        )
        if not a["control"]:
            axial.close(r["predicted"], [0.9308955741778601, 0.0])
        elif a["trip"]:
            axial.close(
                r["predicted"], [-0.048285200349039555, a["sign"] * 0.5021070955482568]
            )
    root = "model/candidate_laws/duet/openwave/velocity/"
    return {
        "heading_veto": dict(
            status="pass",
            source=root + "HEADING.md",
            detail=(
                "Local balance and face changes predict 82 backward refusals on 7,060 jointly "
                "ready returns. After a paid crossing with the writing intact, all 925 "
                "funding refusals point onward."
            ),
        ),
        "axial_motion": dict(
            status="pass",
            source=root + "AXIAL.md",
            detail=(
                "Six guided round trips and a stationary sign give identical paired reply "
                "laws and final sharp-clock tags at 4. An upper reference reads opposite "
                "link shifts of 5/3 radians for the two signs."
            ),
        ),
        "axial_phase_bound": dict(
            status="pass",
            source=root + "RESIDUAL.md",
            detail=(
                "Two terminal settings recover a weighted phase after every retry. "
                "The sharp prediction saturates the real bound 0.930896, excluding "
                "even random extra relative shifts modulo full turns under fixed calibration."
            ),
        ),
    }
