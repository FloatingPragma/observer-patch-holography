"""Two local releases transfer a signed reading between separate pairs."""


def verify():
    from . import (
        class_read,
        decode,
        detector,
        late,
        lottery,
        rare,
        rates,
        reference,
        settlement,
        start,
    )

    if not __debug__:
        raise RuntimeError("Enable assertions")
    start.verify()
    detector.verify()
    sampled = lottery.sample()
    trial = lottery.verify(sampled)
    phase = trial["comparisons"]["late"]
    assert abs(phase["signed"] - phase["expected"]) < 3 * phase["se"]
    clean = rates.compare(trial)
    observed = reference.verify(sampled[0])
    stable = settlement.verify()
    archive = late.verify()
    rare_cases = rare.verify()["panels"]
    table = decode.verify(stable, archive)
    classes = class_read.verify()
    return dict(
        late=phase,
        shots=trial["shots"],
        clean=clean[-1],
        addresses=observed["addresses"],
        rare=len(rare_cases),
        fields=len(table["rows"]),
        trials=archive["total"],
        pairs=classes["opening_counts_by_pairs"],
        ambiguous=classes["collisions"]["classes"],
    )


def checks():
    from . import active, blind, delivered, passive, unselected

    received_sign = verify()
    independent = blind.verify()["addresses"]
    after = delivered.verify()["summary"]
    masked = passive.verify()
    gate = active.verify()
    retries = unselected.verify()["panels"]
    assert masked["padded_words"] * 4 == gate["panels"]
    assert independent["null_tail_bound"] < 0.01
    assert after["complete"] == 4 * received_sign["trials"]
    assert after["misses"] == 0 and after["earlier_match_before_strict"] > 0
    assert gate["counts"]["1"]["moved"] > 0 and not gate["counts"]["0"].get("moved")
    assert all(
        bool(r["counts"].get("arrived")) == (2 * r["arm"] - 1 == r["t"])
        for r in retries
    )
    return {
        "free_signal_phase": dict(
            status="pass",
            detail=(
                f"After a supplied cancellation, {received_sign['late']['count']:,} of "
                f"{received_sign['shots']:,} openings give a funded meeting after two free "
                f"releases. The phase estimate at 6 is {received_sign['late']['phase']:.3f} "
                "radians against 5/18 predicted. A signed work response also fits."
            ),
            source="model/candidate_laws/duet/openwave/free_signal/README.md",
        ),
        "free_funding": dict(
            status="pass",
            detail=(
                "Before any ordinary reserve transfer, both releases precede the probe "
                f"meeting in {received_sign['clean']['observed']:,} openings against "
                f"{received_sign['clean']['expected']:,.1f} expected."
            ),
            source="model/candidate_laws/duet/openwave/free_signal/README.md",
        ),
        "two_reports": dict(
            status="pass",
            detail=(
                f"Two face sums at 1 distinguish all {received_sign['fields']} stable outcomes "
                "for the four specified openings. They predict the reports at 11 in "
                f"{received_sign['trials']} unrestricted runs. Another "
                f"{received_sign['rare']} chosen histories test the missing cost-eight cases."
            ),
            source="model/candidate_laws/duet/openwave/free_signal/TWO.md",
        ),
        "opening_class": dict(
            status="pass",
            detail=(
                "After all loads become single, twelve signed sums identify all "
                f"{received_sign['pairs']['1']['unique']} one-pair openings and "
                f"{received_sign['pairs']['2']['unique']:,} two-pair openings from blank seams. "
                f"The other {received_sign['ambiguous']} pairs of alternatives have identical "
                "readings on selected histories."
            ),
            source="model/candidate_laws/duet/openwave/free_signal/CLASS.md",
        ),
        "free_signal_blind": dict(
            status="pass",
            detail=(
                f"On {independent['eligible']:,} held meetings in an independent batch, "
                f"the signed response is {independent['null_sd_units']:.2f} null standard "
                "deviations above zero. The reader sees no release flag or price."
            ),
            source="model/candidate_laws/duet/openwave/free_signal/BLIND.md",
        ),
        "free_signal_delivery": dict(
            status="pass",
            detail=(
                f"All {after['complete']} readers recover both signed values after local "
                f"receipt, with {after['different_from_seal']} different event identities. "
                "Prior journals are copied at approval."
            ),
            source="model/candidate_laws/duet/openwave/free_signal/DELIVERED.md",
        ),
        "free_signal_gate": dict(
            status="pass",
            detail=(
                f"With selected preparations, a probe moves in {gate['counts']['1']['moved']} "
                f"of {gate['trials_per_arm']:,} first questions against zero on the blank arm. "
                "The sign dependence persists with all preparation tags."
            ),
            source="model/candidate_laws/duet/openwave/free_signal/ACTIVE.md",
        ),
    }
