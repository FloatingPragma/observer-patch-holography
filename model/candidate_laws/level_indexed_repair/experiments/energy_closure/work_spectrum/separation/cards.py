"""Generate the three replay frames from the checked work and outer-aperture records."""

from pathlib import Path
from runpy import run_path
import json
from math import ceil, floor
import sys

HERE = Path(__file__).resolve().parent


def value(label, measured):
    return dict(label=label, value=str(measured))


def price_interval(r):
    lower = floor(100000 * r["lower_cost"])
    upper = ceil(100000 * r["price"][1])
    return f"{lower / 100000:.5f}–{upper / 100000:.5f}"


def lower_margin(r):
    digits = floor(10000 * r["lines"][1]["margin"])
    return f"> {digits / 10000:.4f}"


def build():
    result = run_path(str(HERE / "read.py"))["audit"]()
    a, b, free = (result[k] for k in ("A", "B", "free"))
    return dict(
        id="measured-separation-price",
        rows=["OW-31"],
        title="What does it cost to move the packet outside?",
        preparation="Exchange one compact packet with a distant packet, measure each one's work and then reverse the exchange. Compare two mounted binding sources and an energy-matched free control.",
        scope="The aperture, work meter and energy-conserving dynamics are mounted. Ordinary repair delivers each reading to Ada and Bea. Separation means at least 99% of normalized power at radius 32 or greater in the two enrolled sectors.",
        frames=[
            dict(
                label="Price the separated preparation",
                substrate="Both sources start with the same 63-bin packet. A reversible pulse puts it wholly inside the outer detector; a second pulse returns it.",
                observer="Ada and Bea combine the individual and paired-bin work measurements. Any preparation with 99% outside must meet the predicted lower price, whatever its phases.",
                clock="Each observer decodes both short-dwell work readings on its own paid contacts.",
                reading="The price intervals are disjoint. Both round trips recover the original work reading.",
                values=[
                    value("Original minimum price", price_interval(a)),
                    value("Raised exterior minimum price", price_interval(b)),
                ],
            ),
            dict(
                label="Release the same compact packet",
                substrate="Keep each source fixed and let the starting packet evolve for 64 chamber dwells. On a control arm remove the source and match its starting energy with one common offset.",
                observer="The outer detector measures normalized power after release. On the two binding arms energy conservation limits that power at every dwell.",
                clock="The chamber sets the dwell scale. Ada and Bea date the delivered detector words independently.",
                reading="The control crosses both predicted ceilings even though its starting work and spatial profile agree with the binding arms.",
                values=[
                    value(
                        "Original at 64 dwells",
                        f"{100 * float(a['observed'][-1][0]):.2f}%",
                    ),
                    value(
                        "Raised exterior", f"{100 * float(b['observed'][-1][0]):.2f}%"
                    ),
                    value(
                        "Matched free control",
                        f"{100 * float(free['observed'][-1][0]):.2f}%",
                    ),
                ],
            ),
            dict(
                label="Test the two observed lines",
                substrate="Reproduce each earlier frequency and transmitted power. Measure the work and exterior population of the same normalized optical output.",
                observer="Both filtered outputs on each source have measured energies below the minimum energy compatible with 99% outer occupation.",
                clock="Frequency uses the commissioned chamber standard; the new energy and aperture reports arrive on each observer’s receipt clock.",
                reading="Even the higher line on each source needs additional work to reach the specified separating detector.",
                values=[
                    value("Lower bound · original higher line", lower_margin(a)),
                    value("Lower bound · raised higher line", lower_margin(b)),
                    value(
                        "Optical outputs checked", sum(len(r["lines"]) for r in (a, b))
                    ),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Enable assertions. --write refreshes the replay.")
    encoded = json.dumps(build(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if sys.argv[1:]:
        path.write_text(encoded)
    assert path.read_text() == encoded
