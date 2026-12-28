"""Read bilateral tickets and infer a held-out yield from the two calibration arms."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW / "experiments/particle_identification/matter/neutral_pair"))
from read import read as match_tickets  # noqa: E402 — load the repository-local implementation.

MIXER, RECIPIENT, START, STOP = 0, 11, 14, 18
SOURCES = (3, 11, 5)
SETTINGS = ("through", "left", "right", "alternate")
DOSES = ("blank", "R", "E", "T", "RE", "RT", "ET", "RET", "direct")


def registered_hit(books, roster, setting, order, dose):
    edges, views = match_tickets(books, roster)
    enabled = [s for label, s in zip("RET", SOURCES) if label in dose]
    if order == "reverse":
        enabled.reverse()
    for i, source in enumerate(SOURCES):
        doors = roster[str(source)][0] if str(source) in roster else []
        outgoing = [(peer, ident) for inc, peer, _, _, ident in views[source] if not inc]
        assert len(outgoing) == int(source in enabled)
        if source in enabled:
            offset = dict(through=0, left=1, right=2, alternate=1 + i % 2)[setting]
            assert outgoing[0][0] == doors[(doors.index(MIXER) + offset) % 3]
    admissions = [v for incoming, v, *_ in views[MIXER] if incoming]
    assert admissions == (enabled if setting == "through" else [])
    released = [v for incoming, v, *_ in views[MIXER] if not incoming]
    assert released == (
        [RECIPIENT] if dose == "direct"
        else [SOURCES[i % 3] for i in range(len(admissions) + 1)]
    )
    assert edges[START, RECIPIENT] == edges[STOP, RECIPIENT] == 1
    credits = [(v, c) for incoming, v, _, c, _ in views[RECIPIENT] if incoming]
    assert [c for _, c in credits] == list(range(1, 1 + len(credits)))
    peers = [v for v, _ in credits]
    first, last = peers.index(START), peers.index(STOP)
    assert first < last
    between = peers[first+1:last]
    assert between in ([], [MIXER])
    return len(between), len(admissions), sum(edges.values()), [first + 1, last + 1]


def score():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    result, totals, examples = {}, Counter(), {}
    assert set(data) == {"ascending", "descending"}
    for priority, row in data.items():
        assert len(row["trials"]) == len(SETTINGS) * 2 * len(DOSES)
        for order in ("forward", "reverse"):
            counts = Counter()
            for dose in DOSES:
                for setting in SETTINGS:
                    hit, n, links, ticks = registered_hit(
                        row["trials"][f"{setting}/{order}/{dose}"],
                        row["roster"], setting, order, dose,
                    )
                    counts[dose] += hit
                    totals.update(exposures=1, tickets=links, mixerAdmissions=n)
                    if (priority, order, setting) == ("ascending", "forward", "through"):
                        examples[dose] = dict(startCredit=ticks[0], stopCredit=ticks[1], hits=hit)
            assert counts["blank"] == 0 and counts["direct"] == 4
            assert counts["R"] == counts["E"] == counts["T"] > 0
            assert counts["RE"] == counts["RT"] == 0
            implied = 4 * Fraction(counts["R"], len(SETTINGS))
            held = Fraction(counts["ET"], len(SETTINGS))
            result[f"{priority}/{order}"] = dict(
                exposuresPerDose=len(SETTINGS), hits=dict(counts),
                additiveAmplitudePredictionET=str(implied), measuredET=str(held),
            )
    assert all(group["additiveAmplitudePredictionET"] == "1" and group["measuredET"] == "0"
               for group in result.values())
    return dict(totals=dict(totals), groups=result, throughReceiver11=examples)


def mounted_frames():
    """Decode the independent receiver's paid threshold bits for the two later cards."""
    result = runpy.run_path(str(HERE / "pulse_pair/read.py"))["check"]()
    assert result == json.loads((HERE / "pulse_pair/readings.json").read_bytes())
    cases = result["cases"]
    limits = {mask: set(cases["blank/" + mask]["thresholdsExceededHundredths"])
              for mask in ("100", "010", "001", "110", "101", "011")}
    assert all(99 in limits[mask] and 101 not in limits[mask] for mask in ("100", "010", "001"))
    assert 6 not in limits["110"] and 399 in limits["101"]
    assert not result["blankExceedsMillionth"] and 6 in limits["011"] and 25 not in limits["011"]
    assert cases["blank/011"]["erasedExceedsQuarter"]
    lower = (Fraction(6, 100) - 2 * Fraction(101, 100)) / 2
    upper = (Fraction(25, 100) - 2 * Fraction(99, 100) + Fraction(1, 10**6)) / 2
    return [
        dict(
            label="Calibrate a second receiver with real pulses",
            substrate="On two bounded Level 202 collars, use station 417 for a drive pulse and 167 for a clock payment. Mount the calibrated phase pickup at 160.",
            observer="Station 160 receives the pulses. Station 1601 reads separately funded threshold reports.",
            clock="160 receives fourteen credits in every trial. Open pulses at credits 1, 7 and 14, separately or in the two reference pairs.",
            reading="One reference pair reads low and the other high. A common additive mode predicts held power below 0.22 for an exact dark blank. Allowing the measured blank still puts it below 0.25.",
            values=[
                dict(label="Blank power", value="At most 0.000001"),
                dict(label="Single-pulse powers", value="All greater than 0.99 and at most 1.01"),
                dict(label="Credits 1 and 7", value="At most 0.06"),
                dict(label="Credits 1 and 14", value="Greater than 3.99"),
            ],
            evidence="pulse_pair/README.md",
        ),
        dict(
            label="Compare the held pulse pair with a power-summing control",
            substrate="Open only credits 7 and 14. Process the same paid drive history with the mounted phase pickup and with a reporter that sums the individual powers.",
            observer="Observer 1601 compares the order of the two payers on each fresh report.",
            clock="Both reporters start from the same credit-14 cut of 160. The two receipts in each report advance 1601's own credit clock twice.",
            reading="Only the power sum crosses the threshold. Within the mounted additive pickup the held reading, singles and blank force a negative pulse overlap. Measuring electric charge still requires an identified target and electric coupling.",
            values=[
                dict(label="Held power from threshold reports", value="Greater than 0.06 and at most 0.25"),
                dict(label="Quarter-unit report, phase pickup", value=str(result["orderedPayersAtHeldThreshold"])),
                dict(label="Quarter-unit report, power sum", value=str(result["orderedPayersAfterErasure"])),
                dict(label="Real pulse overlap in the calibrated pickup", value=f"{float(lower):g} < overlap < {float(upper):.7f}"),
            ],
            evidence="pulse_pair/README.md",
        ),
    ]


def replay(result):
    group = result["groups"]["ascending/forward"]
    counts = group["hits"]
    cuts = result["throughReceiver11"]
    enrolled = group["exposuresPerDose"]

    def frame(label, setup, finding, measurements, dose):
        book = cuts[dose]
        return dict(
            label=label, substrate=setup, observer="Receiver 11 and its two marker stations 14 and 18",
            clock=(f"Through setting, opening credit {book['startCredit']}, "
                   f"closing credit {book['stopCredit']} at receiver 11."),
            reading=finding,
            values=[dict(label=name, value=value) for name, value in measurements],
        )

    def hits(key):
        return f"{counts[key]}/{enrolled}"

    return dict(
        id="reference-sign", title="Can two measured source pairs predict a third?",
        rows=["OW-12", "OW-14", "OW-20"],
        preparation="Complete Level 0, three funded sources and four equally enrolled door preparations. A separate bounded Level 202 test uses three timed pulse slots on receiver 160's credit clock.",
        scope="A cyclic receiver fails its held interference prediction. A mounted phase pickup passes a separate held threshold with a power-summing control. The electric transfer calibration remains open.",
        frames=[
            frame("Calibrate the receiver", "Leave all sources off. For the direct control alone, point the mixer toward receiver 11.",
                  "Receiver 11 reads the payment from 0 between its two independent markers.",
                  [("Blank hits", hits("blank")), ("Direct hits", hits("direct"))], "direct"),
            frame("Open the sources separately", "Test the reference R, standard E and target T in turn. Keep the receiver and its markers fixed.",
                  "Every source gives one hit across the same four preparations.",
                  [(f"{key} alone", hits(key)) for key in "RET"], "R"),
            frame("Calibrate two source pairs", "Open the reference with E, then with T.",
                  "Both pairs are dark. If amplitudes add at a common detector, both partners cancel the same reference. Together they must give four times the reference yield.",
                  [("R + E", hits("RE")), ("R + T", hits("RT")),
                   ("Predicted E + T", f"{int(Fraction(group['additiveAmplitudePredictionET'])*enrolled)}/{enrolled}")], "RE"),
            frame("Uncover the held pair", "Open E and T together. Repeat with reverse source order and reverse intake priority.",
                  "Receiver 11 counts zero. On the through setting an earlier payment reached 11 before the opening mark. The independently funded payment went out through another door.",
                  [("Measured E + T", hits("ET")), ("Priority and order combinations", str(len(result["groups"]))),
                   ("Bilateral tickets checked", str(result["totals"]["tickets"]))], "ET"),
            *mounted_frames(),
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    result = score()
    for filename, content in (("readings.json", result), ("replay.json", replay(result))):
        summary = json.dumps(content, sort_keys=filename == "readings.json", indent=2) + "\n"
        path = HERE / filename
        if args.record and filename == "replay.json":
            path.write_text(summary)
        elif args.record and not path.exists():
            with path.open("x") as stream:
                stream.write(summary)
        assert path.read_text() == summary
    print("144 books matched; coherent prediction 4/4, held pair 0/4 in all four groups")
