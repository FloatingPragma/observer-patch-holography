"""Build the threshold-counter replay from the cold-verified receiver books."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
verify = runpy.run_path(str(HERE / "read.py"))["verified"]


def values(**readings):
    return [
        {"label": label.replace("_", " "), "value": str(value)}
        for label, value in readings.items()
    ]


def build():
    calibrate = runpy.run_path(str(HERE / "calibrate.py"))["measure"]
    pilots, staged_held, _, coupled_other_doses = calibrate()
    books = verify()
    staged = books["staged"]
    coupled = books["coupled"]

    # These two-return settings reach thresholds 1 through 6 before a refund.
    def hit(threshold, n):
        b, offset = divmod(threshold - 1, 3)
        return int(coupled[offset + 1, b + 1, n] > 0)

    def mean(table, read):
        return Fraction(
            sum(weight * read(n) for n, weight in table.items()), sum(table.values())
        )

    def fraction(table, n):
        return mean(table, lambda k: hit(n, k) - hit(n + 1, k))

    def first_count(meter):
        return next(n for n in range(11) if meter(n) > 0)

    resident = first_count(lambda n: staged[1, 2, 1, 1, n])
    vacant = first_count(lambda n: staged[1, 2, 1, 0, n])
    blocked_return = first_count(lambda n: staged[1, 3, 1, 1, n])
    allowed_return = first_count(lambda n: coupled[1, 3, n])
    assert (resident, vacant, blocked_return, allowed_return) == (4, 7, 7, 6)

    pure, spread = {3: 1}, {2: 1, 4: 1}
    assert mean(pure, lambda n: n) == mean(spread, lambda n: n) == 3
    triples = [fraction(s, 3) for s in [pure, spread]]
    assert triples == [1, 0]

    # Both ensembles give exactly the same two ideal attenuation readings.
    # The threshold contrast below uses measurements on the coupled gates.
    first, second = {3: 1, 7: 84}, {5: 21, 9: 64}
    moments = [
        [mean(s, lambda n: t**n) for t in (Fraction(1, 2), Fraction(1, 4))]
        for s in (first, second)
    ]
    assert moments[0] == moments[1] == [Fraction(5, 544), Fraction(1, 4096)]
    fives = [fraction(s, 5) for s in (first, second)]
    assert fives == [0, Fraction(21, 85)]

    return {
        "id": "packet-threshold",
        "rows": ["OW-08"],
        "title": "How many deposits reached one inlet?",
        "preparation": "On whole Level 0, payer 25 deposits the entire packet at 8 before either counting station pays. Change the two ready doors. Observer 16 listens for 5 between two receipts from 19.",
        "scope": "Two or three deposits can be counted without resolving their input times or supplying a loss probability. Converting the radiation of an identified pair into counted deposits remains open.",
        "frames": [
            {
                "label": "Load the whole packet before counting",
                "substrate": "The successive doors at 8 and 5 set the minimum input for a signal. Each gate begins with one resident. No funding enters either during loading or reading.",
                "observer": "Observer 16 answers just one question in each exposure. Did 5 pay me after the first marker and before the second?",
                "clock": "Both markers are receipts from 19 in 16’s own book. The markers also delimit empty exposures.",
                "reading": "The four-deposit setting stays quiet on three deposits. Removing the resident at the second gate moves the onset three deposits later.",
                "values": values(
                    First_hit=resident, First_hit_with_empty_second_gate=vacant
                ),
            },
            {
                "label": "Allow an ordinary return payment",
                "substrate": "The downstream counter can pay the upstream one back. Allow both to drain, changing which station gets the first opportunity.",
                "observer": "The same outlet at 16 reports the response. The matching debit and credit at 5 and 8 identify the returned unit.",
                "clock": "Match the payer and receiver tickets in the same pilot-marked exposure.",
                "reading": "The returned unit lowers the seven-deposit threshold by exactly one. Both service orders give the predicted onset.",
                "values": values(
                    Upstream_gate_closed=blocked_return, Both_gates_open=allowed_return
                ),
            },
            {
                "label": "Distinguish sources with the same average",
                "substrate": "Enroll triples alone, or equal numbers of doubles and quadruples. Both source ensembles average three deposits. Repeat with thresholds three and four.",
                "observer": "On each matched enrollment, 16 records the fraction of windows with a payment from 5. Subtract the two hit fractions.",
                "clock": "One binary answer per locally bracketed exposure.",
                "reading": "The difference counts triples exactly, including for a source that sometimes emits more than four deposits.",
                "values": values(
                    Triple_fraction_in_pure_source=triples[0],
                    Triple_fraction_in_mixed_source=triples[1],
                ),
            },
            {
                "label": "Resolve an ambiguity in two sensitivities",
                "substrate": "Prepare doses 3 or 7 with weights 1 and 84. Compare doses 5 or 9 with weights 21 and 64. These are specified enrollments of the measured releases.",
                "observer": "At 16, subtract the coupled-gate hit fraction at threshold six from the fraction at threshold five.",
                "clock": "Keep every marked release, including silence, with the same weights at each threshold.",
                "reading": "Both mixtures predict the same two quiet fractions under ideal attenuation. The outlet’s threshold comparison gives different five-deposit fractions.",
                "values": values(
                    Ideal_quiet_fractions=", ".join(map(str, moments[0])),
                    First_five_fraction=fives[0],
                    Second_five_fraction=fives[1],
                ),
            },
            {
                "label": "Calibrate from the counters’ own receipts",
                "substrate": "Conceal the initial holdings and ready doors. Give one reset copy seven known deposits and let each station pay until it refuses.",
                "observer": "Stations 8 and 5 identify their own first outgoing door and count their receipts and issues. These readings predict what 16 receives on matched copies.",
                "clock": "8 stops counting at its first discharge, before a refund. 5 counts through its own discharge.",
                "reading": "With both counters initially vacant, two different downstream doors give identical journals for zero through six deposits. At seven, one setting pays 16 and the other stays quiet.",
                "values": values(
                    Pilot_releases=pilots,
                    Held_staged_counts=staged_held,
                    Coupled_reports_at_other_doses=coupled_other_doses,
                ),
            },
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    result = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(result)
    assert path.read_text() == result
    print("Verified all five receiver-book replay frames.")
