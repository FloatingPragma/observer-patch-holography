"""Tests of visits, electric work and elapsed time on Duet L0."""


def checks():
    from . import bridge, forced, paired, response, visits, width

    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    proof = forced.verify()
    v = visits.verify()
    b = bridge.verify()
    p = paired.verify()["pooled"]
    t = response.verify()
    w = width.verify()["cases"]
    assert proof["uncompressed_sha256"] == v["uncompressed_sha256"]
    assert proof["reports"] == v["reports"]
    assert proof["distinct_witnesses"] == b["witness_count"]
    assert p["payments"] == t["stays"] + t["count"]
    assert p["returns"] == t["count"]
    assert p["ticks"]["home"] <= t["ticks"]
    assert t["emitter_only"] > 5 and t["given_stays"] > 5
    assert p["additional"]["at"] >= 0.01 > p["additional"]["next"]
    assert w[0]["K"] < 0.75 < w[1]["K"]
    assert all(c["marks"] == 0 for c in w[2:])
    for key in ("first", "last", "raw", "weighted"):
        result = v[key]
        assert result["correct"] == 30 and result["spurious"] == 0
        assert result["directions"]["modes"] == 3
    assert v["independent"]["correct"] == 0

    def checked(page, detail):
        return dict(
            status="pass",
            detail=detail,
            source="model/candidate_laws/duet/openwave/radar/" + page + ".md",
        )

    return {
        "forced_contacts": checked(
            "FORCED",
            f"With at most three neighbours, {b['witness_count']} reports from the first {proof['first_full_closure']} returns to 5 force the map. It predicts {b['angular_pairs']} angular cosines in the pulse chart and {b['matched_bills']} mean signed bills on six prescribed routes. A single writing gives 1 against 19/30.",
        ),
        "paired_visits": checked(
            "VISITS",
            f"Both halves of the {v['reports']} reports recover every link. The weighted response selects three modes and predicts mean work with RMS error {v['weighted']['work_rms']:.5f} before thresholding. Independent visits at the same marginal rates recover no links.",
        ),
        "paired_delay": checked(
            "PAIRED",
            f"With the whole stay assigned to local service, the one-sided 99% upper bound is {p['additional']['maximum']} extra sender ticks in {p['payments']} payments. Travel within stays remains possible.",
        ),
        "return_response": checked(
            "RESPONSE",
            f"Of {t['count']} circuits, {t['zeros'][0]} return before the first ready answer. Duet predicts {t['zeros'][1]:.2f} in expectation and two equal stages with the same mean predict {t['zeros'][2]:.2f}. Sender counts alone give log likelihood ratio {t['emitter_only']:.2f}.",
        ),
        "pair_width": checked(
            "WIDTH",
            f"With shared ready marks and payments, the radial coefficient of centred spread changes from {w[0]['K']:.6f} to {w[1]['K']:.6f} between one and two links. No shared ready mark exists at three links.",
        ),
    }
