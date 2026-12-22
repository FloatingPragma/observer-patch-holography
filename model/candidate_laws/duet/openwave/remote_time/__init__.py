"""First-return comparisons at one fixed source in native Duet."""


def checks():
    """Compare empirical calibration with a separate probability calculation."""
    from ..count_phase import report
    from . import audit, line, reader

    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    stop = report.collect()
    ratio = stop["phase_per_price"]
    held = stop["primary"]["held"]
    gain = sum(held["ready"]) - sum(held["question"])
    assert 0.991 < ratio < 0.993 and 5.4 < gain < 5.5
    remote = audit.collect()["forecast"]
    assert remote["entries"] == 729 and len(reader.senders()) == 16
    bound = line.average(2, 1 / 16, 65536)
    assert bound < 0.06355
    base = "model/candidate_laws/duet/openwave/"
    return {
        "guided_count_phase": dict(
            status="pass",
            detail=(
                f"On 2,048 guided stops the fitted phase per approval divided by the "
                f"independent log price is {ratio:.3f} on the principal branch. Counting "
                f"approvals gains {gain:.2f} log units over questions on 512 reserved tags."
            ),
            source=base + "count_phase/README.md",
        ),
        "remote_return_clocks": dict(
            status="pass",
            detail=(
                f"At probability resolution, {remote['entries']} calculated entries predict "
                "48 launch comparisons across 16 senders for one lower hand at 13. "
                "Local memory accounts for the result."
            ),
            source=base + "remote_time/README.md",
        ),
        "settled_response_limit": dict(
            status="pass",
            detail=(
                "For single loads, stable faces and any finite reserve, the stationary "
                "65,536-mark correlation test at 1/16 radians has magnitude below "
                "0.06355 when intervening reports are hidden. A supplied oscillator exceeds 0.499."
            ),
            source=base + "remote_time/LINE.md",
        ),
    }
