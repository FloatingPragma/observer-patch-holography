"""Build the replay from verified restoration receipts."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    result = run_path(str(HERE / "read.py"))["audit"]()
    same, split = result[(0, 0)], result[(0, 1)]

    def val(label, value):
        return {"label": label, "value": str(value)}

    return {
        "id": "restored-pair-work",
        "title": "What does a pair pay after the ring is restored?",
        "rows": ["OW-16", "OW-31"],
        "preparation": "Identify a single two-grant release from early catcher payments and six bills. Use known single releases to restore the same ring. An independent sequence of 18 paid readings checks that response.",
        "scope": "Both releases are known admissions. This measures recoverable grant work on the prepared ring. A bound excitation and its physical separation energy remain open.",
        "frames": [
            dict(
                label="Read the restoration bill",
                substrate="Compare two admissions at home 0 with one each at homes 0 and 1. The release, detector and restoring probes act on one continuing bank.",
                observer="The six catchers identify the pair. The funding desk totals detector grants and known restoration probes, excluding the original science grants.",
                clock="After the early offer, each catcher finishes its three jobs. Each restoring single is read before the next.",
                reading="The double at one home requires one more restoration probe and twelve more offered grants.",
                values=[
                    val("Same-home restoration probes", same[0]),
                    val("Split restoration probes", split[0]),
                    val("Gross bills, same / split", f"{same[1]} / {split[1]}"),
                ],
            ),
            dict(
                label="Spend the exterior deposits",
                substrate="Each paid catcher turn deposits at twelve exterior homes. On independent copies, buy the same sequence of jobs at all twelve together.",
                observer="The funding desk counts extra grants needed for 175 bilateral payments and five separately recorded physical collector debits. The endpoint words agree on every preparation.",
                clock="Each exterior home buys fifteen successive issues, admitting a grant only upon a local refusal.",
                reading="The stored deposits reduce the price of the same purchase by exactly twelve more grants on the same-home run.",
                values=[
                    val("Saving after same-home release", same[2]),
                    val("Saving after split release", split[2]),
                ],
            ),
            dict(
                label="Compare with the singles",
                substrate="Each restored response is identified independently by eighteen single probes. The calibration purchases pay as much into the exterior accounts as they cost.",
                observer="Subtract the desk’s capture and restoration bill from the measured exterior saving. Compare each of the 21 identified pairs with its own two single-site standards.",
                clock="All agreeing confirmation words return the ring to its original response.",
                reading="Every pair pays exactly the sum of its two singles. The twelve-grant gross difference gives zero difference in net work.",
                values=[
                    val("Blank yield", result[()][3]),
                    val("Single yield", result[(0,)][3]),
                    val("Same-home / split yield", f"{same[3]} / {split[3]}"),
                ],
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions. --write refreshes the replay.")
    deck = build()
    out = HERE / "replay.json"
    if sys.argv[1:]:
        out.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
    assert json.loads(out.read_text()) == deck
