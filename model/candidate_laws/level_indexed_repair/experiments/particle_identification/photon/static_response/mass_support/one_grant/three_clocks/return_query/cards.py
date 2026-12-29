"""Public panels for the direction inquiry, with numbers from the two books."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
survey = run_path(str(HERE / "read.py"))["survey"]


def panel(label, apparatus, observer, clock, reading, *values):
    return dict(
        label=label,
        substrate=apparatus,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
        evidence="README.md",
    )


def build():
    data = survey(202)
    assert data == survey(1)
    orig = [r for r in data if r[3] == "original"]
    off = [r[-1] for r in data if r[3] == "no_query"]
    good = sum(price == int(src != (v - 2) % 6) for v, k, src, arm, price in orig)
    return dict(
        id="ask-after-matched-arrival",
        rows=["OW-29", "OW-30"],
        title="A paid question after identical arrivals",
        preparation="Compare opposite launches on the six receiver and opening pairs that give the same three-contact arrival. A separate motor pays each enrolled catcher.",
        scope="The seller's job identifies which relay was used in the enrolled remote launches. Shorter releases reproduce both answers from ordinary routing.",
        frames=[
            panel(
                "Wait for identical arrivals",
                "On each prepared opening the two remote sources end at the same catcher through the same payer.",
                "The catcher reads four motor payments and then the same science contact.",
                "The first motor payment opens the window. Both flights end three local motor receipts later.",
                "The measured arrival alone leaves the two remote sources tied.",
                ("Matched settings", len(orig) // 2),
                ("Original arrivals", len(orig)),
            ),
            panel(
                "Send a question back",
                "The catcher pays the guide. After two identical contacts the relay offers one of two observed jobs.",
                "Its exterior neighbour tries a fixed sale. Receiving the relay's payment saves the external grant.",
                "The seller records its payment and the relay records the receipt. Each catcher gets a fifth motor mark.",
                "The price identifies all enrolled remote launches. Without the query the same sale always costs one.",
                ("Correct launch directions", f"{good} / {len(orig)}"),
                ("Without query", f"{sum(off)} / {len(off)} cost one"),
            ),
            panel(
                "Shorten the first trip",
                "Launch instead at the questioned relay or the last science payer, delaying admission one or two clock intervals.",
                "The catcher receives the same initial payer sequence. All subsequent query and sale tickets agree with the corresponding long flight.",
                "One or two contacts now lead to the same catch on the same tick.",
                "The reply authenticates the relay's earlier turn. The remote launch is ambiguous when these nearer sources are admitted.",
                ("Possible histories per setting", 4),
                ("Distinct readings", 2),
                ("Best exact identification", "1/2"),
            ),
        ],
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions. --write creates the replay.")
    raw = (json.dumps(build(), indent=2, ensure_ascii=False) + "\n").encode()
    if sys.argv[1:]:
        (HERE / "replay.json").write_bytes(raw)
    assert (HERE / "replay.json").read_bytes() == raw
