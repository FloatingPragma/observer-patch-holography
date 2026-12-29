"""Verify the viewer readings against both counters' paid jobs."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    reader = run_path(str(HERE / "read.py"))
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    tags, prices, summaries = reader["main"](raw)
    initials = {reader["N"]: "near", reader["P"]: "pilot"}

    def word(side):
        return " then ".join(initials[x] for x in tags[f"{side}/0/2/1/source"])

    def price(swap):
        return ", ".join(map(str, prices[f"0/{swap}/2/1/source"]))

    def value(label, v):
        return dict(label=label, value=str(v))

    main, control = summaries[0]
    return {
        "id": "heralded-branch-coincidence",
        "rows": ["OW-08", "OW-29", "OW-31"],
        "title": "An early tag and two paid jobs",
        "preparation": "Fund a two-grant common source. F receives from the near station and a pilot. Two downstream counters bid one grant each on separate jobs.",
        "scope": "The guides and pilot appointment are prepared. Ordinary routing accounts for the coincidence. Radiation identity and spectral energy remain open.",
        "frames": [
            dict(
                label="Read the two arrivals",
                substrate="The source can pay near then B, or E then near. The pilot pays after the first source opportunity.",
                observer="F reads only its own two signed receipts. Neither counter has received a payment.",
                clock="Order at F. The appointment is supplied and F pays a return after its second receipt.",
                reading="The two orders distinguish the prepared alternatives. An earlier or later pilot can erase the distinction.",
                values=[
                    value("Near-first release", word(0)),
                    value("E-first release", word(1)),
                ],
            ),
            dict(
                label="Exchange the guides",
                substrate="F pays back through the near station to the source. After that receipt the source funds both gates. Only the previously funded gate can pay onward.",
                observer="Each counter offers its own job and keeps the payer and payee tickets. Exchange the two gate exits while keeping the counters’ final inlets fixed.",
                clock="The signed chain from F to the selected counter orders the records across observers.",
                reading="The same early tag predicts opposite work discounts after the guide exchange.",
                values=[
                    value("Near-first job prices", price(0)),
                    value("After exchanging guides", price(1)),
                ],
            ),
            dict(
                label="Ask whether both jobs pay",
                substrate="Compare the two possible two-grant releases with an equal mixture of one near-first grant and three E-first grants. Keep the same pilot and counters.",
                observer="The counters compare one-grant bids on the same preparation. Each can pay on half of the settings in either comparison.",
                clock="Each counter bids after free clearance and records its own successful issue or refusal.",
                reading="Equal early-tag frequencies, mean source funding and individual work rates conceal different joint work. Both jobs can genuinely pay on one shot.",
                values=[
                    value("Two-grant joint work fraction", main[2]),
                    value("One/three joint work fraction", control[2]),
                ],
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions. --write refreshes the local deck.")
    deck = build()
    dest = HERE / "replay.json"
    if sys.argv[1:]:
        dest.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
    assert json.loads(dest.read_text()) == deck
