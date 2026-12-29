"""Build the common-source replay from the archived observer comparisons."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def build():
    reader = runpy.run_path(str(HERE / "read.py"))
    spills, rewound, _ = reader["audit"]()
    direct = spills[0, 0]
    distinct = sum(n for (u, v), n in spills.items() if u != v)
    data = reader["load"]("books.json.gz")
    prices = [len(data["prices"][f"{n}/0"][6]) - 1 for n in (438, 365)]
    return {
        "id": "common-source-catcher",
        "rows": ["OW-07", "OW-16", "OW-31"],
        "title": "Can a catcher identify where a pair started?",
        "preparation": "Six occupied ring homes each have a vacant near catcher. Its first paying door leads to a vacant further catcher. Release two unmarked grants together and let ordinary repair clear.",
        "scope": "A paid outer job identifies a common source on this preparation. Spin statistics, physical binding energy and the hydrogen interaction still need independent measurements.",
        "frames": [
            {
                "label": "Ask the outer observer",
                "substrate": "Launch twice from 32670721 on two different door settings. After clearance offer the same job to 32670723 on a copy.",
                "observer": "32670723 and its payee compare their pages. Count how many additional grants bought that first job.",
                "clock": "The receiving observer records its own receipt and subsequent successful payment.",
                "reading": "The identical two-grant launch sometimes leaves spendable work at the further observer.",
                "values": [
                    {"label": "Opening 438, grants needed", "value": str(prices[0])},
                    {"label": "Opening 365, grants needed", "value": str(prices[1])},
                ],
            },
            {
                "label": "Withhold both launch addresses",
                "substrate": "Test every unordered source pair on all 729 initial ring settings. Keep the doors left by actual payments.",
                "observer": "The further catcher identifies the unique possible common source whenever it receives a payment. Silence leaves several preparations possible.",
                "clock": "Compare bilateral payments through clearance and the subsequent paid job.",
                "reading": "The single-source books predict every simultaneous pair. The preparations with distinct sources never reach a further catcher.",
                "values": [
                    {
                        "label": "Outer readings for one repeated source",
                        "value": f"{direct} / 729",
                    },
                    {
                        "label": "Outer readings for distinct sources",
                        "value": f"{distinct} / 10,935",
                    },
                ],
            },
            {
                "label": "Test the detector preparation",
                "substrate": "First restore the ring doors between separate releases. Then prefill the near catchers and launch one grant.",
                "observer": "Neighbouring sources can then yield matching exits on the reset singles. With residents already at the near catchers every tested single leaves an outer payment.",
                "clock": "Each control uses a fresh preparation and the original receivers' payment clocks.",
                "reading": "The source inference requires the measured empty-catcher condition and the shared history of the ring doors.",
                "values": [
                    {
                        "label": "Adjacent, matching reset exits",
                        "value": f"{rewound[0, 1]} / 729",
                    },
                    {
                        "label": "Prefunded singles reaching outer layer",
                        "value": str(sum(len(x) for x in data["funded"].values()))
                        + " / 60",
                    },
                ],
            },
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    deck = build()
    file = HERE / "replay.json"
    if args.check:
        assert deck == json.loads(file.read_text())
    else:
        file.write_text(json.dumps(deck, indent=2, ensure_ascii=False) + "\n")
