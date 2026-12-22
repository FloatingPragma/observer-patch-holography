"""Round-trip comparisons on the 20-home Duet candidate."""


def checks():
    from . import boundary, reversal

    data = boundary.verify()
    times = data["times"]
    assert times["all"]["two"] == [386, 205, 77, 18, 4]
    assert times["all"]["max_abs"] < 0.041 and times["mixed"]["max_abs"] > 0.22
    assert data["flux"]["different"] == 15833 and data["flux"]["unanimous"] == 8618
    quiet, plus, minus = reversal.verify()["trials"]
    assert quiet["scans"][0] == quiet["scans"][1] == quiet["scans"][2]
    assert plus["scans"][1]["sums"][7] == -1 and minus["scans"][1]["sums"][7] == 1
    root = "model/candidate_laws/duet/openwave/echo/"
    return {
        "incoming_chain": dict(
            status="pass",
            source=root + "ONSET.md",
            detail=(
                "Incoming chains on 0's questions predict round-trip frequencies within "
                "0.041 through 24 questions. Four returns via 13 take two questions. "
                "The comparison measures opportunities for communication."
            ),
        ),
        "payment_current": dict(
            status="pass",
            source=root + "PAYMENT.md",
            detail=(
                "All 15,833 face intervals with net circulation retain their signed "
                "reading. A guided payment and reversal agree. Opposite load repairs "
                "give opposite unit changes on the same detector."
            ),
        ),
    }
