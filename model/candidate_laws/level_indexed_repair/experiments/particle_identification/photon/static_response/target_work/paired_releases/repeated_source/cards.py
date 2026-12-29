"""Build the five-round source identification replay from measured prices."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    panels = run_path(str(HERE / "read.py"))["audit"]()
    prices = lambda label: " ".join(map(str, panels[label][-1]))
    last = next(i for i, p in enumerate(panels["last"][1::2], 1) if 0 in p)
    return {
        "id": "repeated-pair-sources",
        "rows": ["OW-07", "OW-16", "OW-31"],
        "title": "Which two homes repeatedly released the work?",
        "preparation": "Keep six ring homes and their six neighbouring catchers occupied. Each catcher buys three jobs after every release and leaves its doors ready for the next measurement.",
        "scope": "The mystery pair stays fixed for five trials. A changing pair can reproduce every recorded price. Exchange phase and binding energy require other measurements.",
        "frames": [
            {"label": "Count the grants",
             "substrate": "Commission the ring, admit a fixed mystery pair, clear the ring and offer each catcher three jobs.",
             "observer": "A catcher records one extra grant for each refusal before its three successes. The six catchers pool their prices.",
             "clock": "Each catcher uses its ordered arrivals, refusals and three payments.",
             "reading": "A pair's two arrivals save two grants across the six catchers. Each catcher returns to its original balance and door.",
             "values": [{"label": "Combined price after a pair", "value": str(sum(panels["four-0"][0]))},
                        {"label": "Combined blank price", "value": str(sum(panels["blank"][0]))}]},
            {"label": "Compare the fifth round",
             "substrate": "Two preparations give the same six prices on each of the first four trials. Keep their books and repeat once more.",
             "observer": "Pool the fifth prices without showing the sources or the opening doors to the reader.",
             "clock": "Five successively completed three-payment tests at each catcher.",
             "reading": "The fifth measurement distinguishes the adjacent pair from two releases at the same home. All 21 fixed source pairs can be identified.",
             "values": [{"label": "Adjacent releases", "value": prices("four-0")},
                        {"label": "Repeated source 1", "value": prices("four-1")}]},
            {"label": "Try to fool the detector",
             "substrate": "Change only the fifth pair. In a separate run admit a known single before each pair and advance that source after three trials.",
             "observer": "The pooled reader sees identical five-round prices after the substitution. With a fixed common source its own catcher can identify it alone when all three jobs need no extra grant.",
             "clock": "Read the known single and the mystery pair in separately completed tests.",
             "reading": "Source identification requires the fixed-pair preparation. A weaker single-catcher test can take much longer.",
             "values": [{"label": "Identical prices after substitution", "value": "5 / 5 rounds"},
                        {"label": "Latest first zero price", "value": str(last)}]},
        ],
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--write"])
    dest = HERE / "replay.json"
    deck = build()
    if sys.argv[1:]:
        dest.write_text(json.dumps(deck, indent=2, ensure_ascii=False) + "\n")
    assert json.loads(dest.read_text()) == deck
