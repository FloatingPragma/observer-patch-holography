"""Classify unnamed outer-work books with the previously issued inner calibration only."""

import argparse
from base64 import b64decode
import json
from pathlib import Path
import sys
import zlib

HERE = Path(__file__).resolve().parent
CHAMBER = HERE.parents[1] / "openwave/chamber"
sys.path.insert(0, str(CHAMBER))
from read import decode, estimate, T, GAIN, ERR  # noqa: E402

SITES = (318, 319, 320, 321)
OPENINGS = {
    "unaltered": (320, 0.0),
    "step-20": (320, 0.04),
    "half-step": (320, 0.02),
    "one-bin-later": (321, 0.04),
    "distant-step": (384, 0.04),
}


def single_reader(book, baseline):
    codes = decode(book)
    assert len(codes) == 8
    tape = zlib.decompress(b64decode(book["compactBook"]))
    gate = book["gateEnd"]
    samples = book["sampleEntries"]
    received = set(range(3, 6))
    assert all(0 < i <= gate for i in samples)
    expected_ends = [gate + book["frameEntries"] * (2 + 24 * (i + 1)) for i in range(8)]
    assert expected_ends == book["wordCompleteEntries"]
    cuts = samples + expected_ends
    clock = 0
    pos = 0
    for cut, stamp in zip(
        cuts, book["sampleCredits"] + book["wordCompleteCredits"], strict=True
    ):
        clock += sum(x in received for x in tape[pos:cut])
        assert clock == stamp
        pos = cut
    means = [(8 * codes[i + 1] - codes[i]) / (3 * T * GAIN) for i in range(0, 8, 2)]
    measurements = []
    for i, j in enumerate(SITES[:-1]):
        center = means[i + 1] - means[i]
        work = [center - 2 * ERR, center + 2 * ERR]
        # Midpoint flux / exact integral of 1/r^2 on each small interval
        # equals 1 - (step/(2*midpoint))^2. The kinetic diagonal cancels.
        denom = j * (j + 1)
        smooth = [
            baseline[0] / denom * (1 - (1 / (2 * j * 1024)) ** 2),
            baseline[1] / denom,
        ]
        excess = [work[0] - smooth[1], work[1] - smooth[0]]
        measurements.append(
            dict(gap=[j, j + 1], work=work, smooth=smooth, extra=excess)
        )
    allowed = []
    for candidate, (start, height) in OPENINGS.items():
        compatible = True
        for measure in measurements:
            a, b = measure["gap"]
            jump = height if a < start <= b else 0
            lo, hi = measure["extra"]
            compatible &= lo <= jump <= hi
        if compatible:
            allowed.append(candidate)
    return dict(
        codes=codes,
        samples=book["sampleCredits"],
        reports=book["wordCompleteCredits"],
        measured=measurements,
        compatible=allowed,
    )


def display(interval):
    # Outward rounding for quoted energy intervals, including negative endpoints.
    import math

    lo, hi = interval
    return f"{math.floor(lo * 100000) / 100000:.5f} to {math.ceil(hi * 100000) / 100000:.5f}"


def card(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def replay(reports):
    trial = {x["opening"]: x for x in reports if x["level"] == 202}
    on = trial["step-20"]
    off = trial["unaltered"]
    half = trial["half-step"]
    later = trial["one-bin-later"]
    a = on["observers"]["Ada"]
    b = on["observers"]["Bea"]
    clock = (
        f"Ada {a['reports'][5]} · Bea {b['reports'][5]} credits after the sixth word"
    )

    def step(row, i=1):
        return display(row["observers"]["Bea"]["measured"][i]["extra"])

    return dict(
        id="outer-binding",
        title="Two observers measure the outer step in a radial chamber",
        rows=["OW-20", "OW-31"],
        preparation="Prepare one site at each of four radial bins. Keep the earlier work meter, common radial ruler and funded Ada–Bea link. Compare the original and stepped chambers with three controls.",
        scope="A static-work reading distinguishes the two previously documented optical rivals on this mounted chamber. Finite aperture, the supplied radial operator and the energy and length standards limit the claim.",
        frames=[
            card(
                "Mark the eight sample slots",
                "The apparatus assigns the first eight direct Ada–Bea contacts to the eight external quadrature readings, two per radial bin.",
                "Ada and Bea, each on their own direct-contact book",
                f"Ada credits {a['samples'][0]}–{a['samples'][-1]} · Bea {b['samples'][0]}–{b['samples'][-1]}",
                "Each book identifies the sample slots. Their signed values become readable when the later funded messages arrive.",
                [
                    ("Bins", "318, 319, 320, 321"),
                    ("Mounted edge radius", "20 at bin 320"),
                ],
            ),
            card(
                "Read the unaltered chamber",
                "The funded encoder sends the signed words in equal-cost symbols.",
                "Ada and Bea",
                clock,
                "The central gap agrees with the smooth continuation calibrated inside.",
                [("Extra work, 319→320", step(off)), ("Range unit", "Mounted energy")],
            ),
            card(
                "Read the held step",
                "The same preparations are repeated on the second chamber. The decoder receives its own eight codes with the opening label hidden.",
                "Ada and Bea",
                clock,
                "The extra work across the edge is positive and resolved on both clocks. The static books distinguish this chamber before any optical lookup.",
                [
                    ("Extra work, 319→320", step(on)),
                    (
                        "Against measured original",
                        display(on["observers"]["Bea"]["pairedWork"][1]),
                    ),
                    ("Mounted step", "+0.04"),
                ],
            ),
            card(
                "Halve and move the step",
                "In separate controls the mounted step is halved, or displaced outward by one radial bin.",
                "Ada and Bea",
                f"Complete messages · Ada credit {a['reports'][-1]} · Bea credit {b['reports'][-1]}",
                "Both the amount and the adjacent gap where it appears can be distinguished on these books.",
                [
                    ("Half step, 319→320", step(half)),
                    ("Moved step, 319→320", step(later)),
                    ("Moved step, 320→321", step(later, 2)),
                ],
            ),
            card(
                "Change a more distant shell",
                "A further control introduces the same +0.04 step at radius 24, beyond all four sites.",
                "Ada and Bea",
                f"Complete messages · Ada credit {a['reports'][-1]} · Bea credit {b['reports'][-1]}",
                "Both complete observer books agree byte for byte with the unaltered chamber. These static readings leave the distant potential undetermined.",
                [
                    ("First changed bin", "384"),
                    ("Highest sampled bin", "321"),
                    ("Matching observer histories", "2 of 2 on each mount"),
                ],
            ),
        ],
    )


def inspect(captures):
    # Only older inner-site calibration data are used, with peak/spectrum files unopened.
    old = json.loads((CHAMBER / "books.json").read_text())
    refs = {arm["level"]: arm for arm in old["arms"] if arm["label"] == "original"}
    reports = []
    for arm in captures:
        ref = refs[arm["level"]]
        readouts = {}
        for who, book in arm["books"].items():
            a = estimate(ref["settings"], decode(ref["books"][who]))[
                "stencilAttraction"
            ]
            readouts[who] = single_reader(book, a)
        label = arm["opening"]
        expected = (
            ["unaltered", "distant-step"]
            if label in ("unaltered", "distant-step")
            else [label]
        )
        assert all(r["compatible"] == expected for r in readouts.values())
        assert readouts["Ada"]["measured"] == readouts["Bea"]["measured"]
        assert readouts["Ada"]["codes"] == readouts["Bea"]["codes"]
        reports.append(
            dict(
                opening=label, level=arm["level"], paid=arm["paid"], observers=readouts
            )
        )
    for level in (4, 202):
        studied = {r["opening"]: r["observers"] for r in reports if r["level"] == level}
        for label, views in studied.items():
            start, height = OPENINGS[label]
            for who, view in views.items():
                # Direct difference of two observed work contrasts, independent of
                # the smooth shape and its coefficient; common energy unit retained.
                paired = []
                for meas, base in zip(
                    view["measured"], studied["unaltered"][who]["measured"], strict=True
                ):
                    left, right = meas["work"], base["work"]
                    interval = [left[0] - right[1], left[1] - right[0]]
                    target = height if meas["gap"][0] < start <= meas["gap"][1] else 0
                    assert interval[0] <= target <= interval[1]
                    if target > 0:
                        assert interval[0] > 0
                    paired.append(interval)
                view["pairedWork"] = paired
        group = {arm["opening"]: arm for arm in captures if arm["level"] == level}
        assert set(group) == set(OPENINGS)
        assert group["unaltered"]["books"] == group["distant-step"]["books"]
        assert (
            group["unaltered"]["nativeJournalSHA256"]
            == group["distant-step"]["nativeJournalSHA256"]
        )
        assert len({r["paid"] for r in group.values()}) == 1
        assert len({tuple(sorted(r["funding"].items())) for r in group.values()}) == 1
    return reports, replay(reports)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    if not __debug__:
        arg.error("Run with assertions enabled")
    arg.parse_args()
    reports, cards = inspect(json.loads((HERE / "books.json").read_text()))
    assert reports == json.loads((HERE / "readings.json").read_text())
    assert cards == json.loads((HERE / "replay.json").read_text())
    for row in reports:
        b = row["observers"]["Bea"]
        print(
            row["level"],
            row["opening"],
            b["compatible"],
            [display(m["extra"]) for m in b["measured"]],
        )
