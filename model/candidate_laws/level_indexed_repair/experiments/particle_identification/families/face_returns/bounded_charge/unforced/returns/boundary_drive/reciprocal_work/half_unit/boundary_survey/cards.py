"""Make the boundary-work replay from verified local bids."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    x = run_path(str(HERE / "read.py"))["audit"]()

    def val(label, n):
        return {"label": label, "value": str(n)}

    return {
        "id": "boundary-stock-work-unit",
        "rows": ["OW-01"],
        "title": "One work unit at every working home",
        "preparation": "Start from one resident at every working home. At each of the 326 boundary payers, compare a paid full turn with the same receiver jobs after that turn is withheld.",
        "scope": "A conserved harmonic work meter must reproduce each payer’s measured net cost. Applying this result to electron charge on separated products requires an independent identification.",
        "frames": [
            dict(
                label="Buy one full turn",
                substrate="Only the enrolled boundary payer is offered jobs until it has paid all three doors. Every refused bid admits one actual grant.",
                observer="The payer records collector debits. Its working neighbours receive their payments and each buys a return to the payer, on the same continuing bank. They repeat those jobs on a matched dark bank.",
                clock="Every desk admission, response and bilateral return is recorded on the local issue or receipt that triggers it.",
                reading="Each of the 548 working receipts saves exactly one grant on the receiving observer’s return job. The three doors at 6259 include two collector debits and a working payment to 6010.",
                values=[
                    val("Grants for all full turns", x["funding"]),
                    val("Grants saved at working neighbours", x["working"]),
                    val("Collector debits", x["outlets"]),
                ],
            ),
            dict(
                label="Use all the local prices",
                substrate="Keep each payer’s net deficit separately. The stock coefficient of a harmonic meter is the mean of its three target prices, allowing separate prices on each collector door.",
                observer="Each boundary payer’s measured deficit equals its number of collector doors. Every working home has a route to the boundary.",
                clock="No elapsed time or synchronization enters the full-turn comparisons.",
                reading="The finite maximum principle now forces the stock work coefficient to equal one at all 6,426 working homes. The earlier half and three-quarter calibrations fail individual prices.",
                values=[
                    val("Independently priced payers", x["boundary"]),
                    val("Stock coefficients fixed", x["sites"]),
                    val(
                        "Local deficits missed by earlier meters",
                        " / ".join(map(str, x["missed"])),
                    ),
                ],
            ),
            dict(
                label="Check what remains free",
                substrate="A full turn through a two-outlet home fixes the sum of two collector prices. The earlier aggregate surveys sometimes isolate an individual outlet.",
                observer="An earlier survey recorded just one collector debit at 6259’s door 0. Its unit price and the new two-grant sum fix both of that payer’s outlet prices.",
                clock="The collector never reports a receipt. Its working payer supplies the signed debit.",
                reading="Elsewhere, opposite outlet changes can preserve every measured total. Stock work is fixed across this bounded apparatus. Identifying an electric charge remains a separate measurement.",
                values=[val("Door 0 at 6259", "1"), val("Door 2 at 6259", "1")],
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("Use assertions. --write refreshes the replay.")
    deck = build()
    dst = HERE / "replay.json"
    if sys.argv[1:]:
        dst.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
    assert json.loads(dst.read_text()) == deck
