"""Travel, orientation and a separate clock comparison on Duet L0."""


def checks():
    from . import chart, forecast, star, survey

    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    axes = survey.verify()
    scores = forecast.verify()
    geometry = chart.verify()
    timing = star.verify()
    assert geometry["first"]["sha256"] == scores["sha256"]
    primary = scores["opening_0"]["scores"]["reverse_on_descent"]
    assert primary["excess"] > 3 * primary["conditional_sd"]
    fresh = geometry["second"]["origins"]["0"]
    assert fresh["chart_loss"] > fresh["internal_loss"]
    assert abs(geometry["star_ratio"] - 5 / 3) < 1e-11

    def checked(page, detail):
        return dict(
            status="pass",
            detail=detail,
            source="model/candidate_laws/duet/openwave/frames/" + page + ".md",
        )

    trace = axes["1"]["inference"]["loop_traces"]["compensated"]
    return {
        "orientation": checked(
            "AXES",
            f"At five homes the three inferred axes have cosine −1/√5. After a hold and move on each contact around the pentagon the double returns with polarization trace {trace:.3f}. A waiting partner changes the trace.",
        ),
        "free_orientation": checked(
            "FREE",
            f"Four tables at 0 predict both terminal probabilities on {scores['opening_0']['runs']} free releases. On {geometry['second']['count']} further launches the 0 sign has total squared error {fresh['internal_loss']:.2f} with internal turns and {fresh['chart_loss']:.2f} with the additional spatial transport.",
        ),
        "transported_frame": checked(
            "CHART",
            f"The angle fit gives K=3/4 with a unit rim. Its predicted transverse cosine magnitude is {abs(geometry['transverse']['chart']):.6f} versus 1 measured. Even arbitrary axis orientations cannot repair the five-edge sign constraint.",
        ),
        "star_clock": checked(
            "STAR",
            f"A ready reply without travel calibrates {timing['calibration']['paired']:.6f} radians. The six retraced paths give relative counts 1, 1, 1, 2, 2, 2. No smooth metric realizes all six exactly as shortest distances.",
        ),
    }
