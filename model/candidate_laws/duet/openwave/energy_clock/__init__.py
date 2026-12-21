"""Antipodal energy placements and two paid clocks on Duet L0."""


def checks():
    from . import (
        bounds,
        calibrate,
        draw,
        echo,
        fixed,
        landmarks,
        prepare,
        profile,
        rim,
        stationary,
        weigh,
    )

    if not __debug__:
        raise RuntimeError("Enable assertions")
    prepare.verify()
    calibrated = calibrate.verify()
    meter = weigh.verify()
    assert len(meter["cases"]) == 4 and calibrated["branches"] == 6840
    stationary_readings = stationary.verify()
    controls = fixed.verify()
    a, b = controls["cuts"]
    assert (
        a["readings"]["internal"]["entropy_slope"]
        > b["readings"]["internal"]["entropy_slope"]
    )
    walls = rim.verify()
    visits = landmarks.verify()
    work = profile.verify()
    predicted = echo.verify()
    certified = bounds.verify()
    fresh = draw.verify()
    for j, arm in fresh["arms"].items():
        n = fresh["attempts_each"]
        theory = predicted["unmixed"][j]
        p = theory["probability"]
        assert abs(arm["replies"] - p * n) < 5 * (n * p * (1 - p)) ** 0.5
        assert arm["chi2"] < 16
        intervals = certified["intervals"][j]
        for key in ("ticks", "questions"):
            for k, val in enumerate(theory[key]):
                assert abs(arm[key]["mean"][k] - val) < 5 * arm[key]["se"][k]
        for pair, value in zip(
            [intervals["probability"], *intervals["ticks"]],
            [p, *theory["ticks"]],
            strict=True,
        ):
            assert pair[0] <= certified["scale"] * value <= pair[1]

    def checked(page, detail):
        return dict(
            status="pass",
            detail=detail,
            source="model/candidate_laws/duet/openwave/energy_clock/" + page + ".md",
        )

    arms = fresh["arms"]
    return {
        "energy_location": checked(
            "WEIGH",
            f"The original cancellations and separate paired probes locate the same stored unit in all {len(meter['cases'])} arrangements. Changing an intervening face breaks the probe calibration.",
        ),
        "energy_echo": checked(
            "ECHO",
            f"Home 5 counts {arms['A']['ticks']['mean'][0]:.2f} and {arms['B']['ticks']['mean'][0]:.2f} ticks on matched returns against {predicted['unmixed']['A']['ticks'][0]:.2f} and {predicted['unmixed']['B']['ticks'][0]:.2f} predicted. Moving only the written unit changes neither clock law.",
        ),
        "energy_equilibrium": checked(
            "NESTED",
            f"At equilibrium over {stationary_readings['placements']} allocations the same positive shift gives decreasing entropy slopes for all three nested readings. With all directly witnessed faces a nondecreasing fit misses by at least 0.5493 nats per unit on one size.",
        ),
        "energy_boundary": checked(
            "RIM",
            f"On {len(walls['regions'])} separating regions the complete later crossing measurements agree despite a unit of extra work inside. Local receipt histories and signed readings away from the boundary can still distinguish the preparations.",
        ),
        "energy_landmarks": checked(
            "LANDMARKS",
            f"Across {2 * visits['reports_per_block']:,} returns to home 5, switching the detector from 19 to 17 lowers the observed visit fraction by {visits['switched_drop']:.3f}. Counting waits or using prices predicts the same two corrected frequencies.",
        ),
        "energy_profile": checked(
            "PROFILE",
            f"Neutral visits predict all {len(work['equal_route_contrasts'])} electric work contrasts averaged over six antipodal routes. The direct 0–1 probe gives {work['direct_01_contrast']} where the circulation-free prediction gives {work['direct_01_irrotational']}.",
        ),
    }
