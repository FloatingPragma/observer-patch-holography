"""Generate the replay from the paid outlet counts and certified rational bounds."""

import json
from math import ceil, floor
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def display(interval, digits):
    precision = 10**digits

    def number(q):
        whole, part = divmod(q, precision)
        return f"{whole}.{part:0{digits}d}"

    a, b = interval
    return number(floor(a * precision)) + "–" + number(ceil(b * precision))


def frame(label, substrate, observer, clock, reading, values, evidence):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=v) for k, v in values],
        evidence=evidence,
    )


def deck():
    a, b, r1, r2 = run_path(str(HERE / "read.py"))["verify"]()
    fine = run_path(str(HERE / "certificate.py"))["verify"]()
    return {
        "id": "two-outlet-meters",
        "title": "Do two outlet meters agree after sharing a unit?",
        "rows": ["OW-01", "OW-12", "OW-20"],
        "preparation": "On the bounded Level 202 patch, supply 163,840 grants to station 639 or to 5929. Let each run settle. Keep the same books for both measurements.",
        "scope": "These are two conserved readings of ordinary outlet traffic. Their disagreement tests whether a common reference grant selects one electric charge.",
        "frames": [
            frame(
                "Count the same paid exits twice",
                "Sort the 430 collector doors by paying station and door. Count alternate doors, then count the first 215. The panels share 108 doors.",
                "When 639 is funded, both counters increase. When 5929 is funded instead, the alternating count rises while the contiguous count falls.",
                "Each working payer supplies its own first and last debit records at each used collector door. Both tallies use the same clearance.",
                "Changing which receipts count reverses the order of the two sources.",
                [
                    ("Alternating, 639 / 5929", f"{a[0]:,} / {b[0]:,}"),
                    ("First half, 639 / 5929", f"{a[1]:,} / {b[1]:,}"),
                ],
                "README.md",
            ),
            frame(
                "Use the same reference grant",
                "On each meter set its conserved stock coefficient at 639 to one. Its blank has zero excess.",
                "Bound the 5929 response from the terminal payments, allowing the maximum work that could remain in every incomplete door turn.",
                "The 163,840 grants use a fresh opening with every door advanced twice. Both earlier openings also separate the normalized responses.",
                "No single source reading multiplied by a constant gain fits both panels.",
                [
                    ("Alternating gain ratio", display(r1, 3)),
                    ("First-half gain ratio", display(r2, 3)),
                ],
                "../held.json.gz",
            ),
            frame(
                "Resolve the apparent half",
                "Use only the installed graph and the locations of the counted doors to calculate each calibrated stock coefficient.",
                "The first-half counter's 5929 reading lies just above one half. The alternating counter's reading exceeds one on the same standard.",
                "This calculation predicts a conserved coefficient independently of the duration or order of the clearance.",
                "An independent electric response of the same products would be needed to identify either meter as a charge measurement.",
                [
                    ("Alternating", display(fine[0], 6)),
                    ("First half", display(fine[1], 6)),
                ],
                "certificate.py",
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    target = json.dumps(deck(), ensure_ascii=False, indent=2) + "\n"
    (HERE / "replay.json").write_text(target)
