"""Prepare the local observer replay from the verified receipt archives."""

import argparse
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, values):
    return dict(
        label=label,
        substrate=substrate,
        observer=observer,
        clock=clock,
        reading=reading,
        values=[dict(label=k, value=str(v)) for k, v in values],
    )


def replay():
    yes, changed, mute = json.loads((HERE / "four-readings.json").read_bytes())
    five = json.loads((HERE / "five-readings.json").read_bytes())
    local = yes["readings"]
    witness = next(r for r in local["witnesses"] if r["mask"] == 9)
    assert witness["receiver"] == 14 and witness["firstReceivedEntriesAndCredits"] == {
        "3": [197, 98],
        "0": [200, 99],
    }
    return dict(
        id="third-direction",
        title="Can four lights distinguish a plane from space?",
        rows=["OW-21", "OW-27"],
        preparation="On settled whole Level 0, stations 17, 20, 31 and 34 offer four different markers during the same 178-unit release at station 0. A separate ordinary Level 3 run tests five installed sources.",
        scope="The receipts exclude two ideal flat 2+1 light-front models if their optical assumptions hold. Relayed marked payments also admit a line with extra possible causal links. Physical light-front calibration remains open.",
        frames=[
            frame(
                "Read four switches on the same flight",
                "On opening 1901, enable A, B, C and D on the four source registers. Only an actual received packet can add a tag to another station’s notebook.",
                "Thirty-four stations outside the four sources",
                "Each station’s own paid receipts after the grant",
                "Pooling the receipts gives every possible combination of four previously seen markers.",
                [
                    ("Positive receipts", local["nonSourceReceipts"]),
                    ("Distinct combinations", len(local["masks"])),
                ],
            ),
            frame(
                "Hear D and A before B and C",
                "Station 34 supplied D. Station 17 supplied A. Station 11 now pays 14 on side 0.",
                "Station 14",
                "D at credit 98, A at credit 99",
                "14 records D and A alone once. The incoming payment carries A. Its earlier paid receipt accounts for D.",
                [
                    ("Local entry", witness["entry"]),
                    ("Payer’s ticket ordinal", witness["ticketOrdinal"]),
                    ("Occurrences of this combination", local["histogram"]["9"]),
                ],
            ),
            frame(
                "Remove that one observation",
                "Place four simultaneous point emitters on a plane. Test which groups of emitters can reach an event by direct light.",
                "A proposed independent light-front detector",
                "Model flight times in a single common rest frame",
                "Explicit plane circles reproduce all fifteen other subsets. Direct light from tetrahedral emitters can give all sixteen in three spatial dimensions.",
                [
                    ("Subsets in the planar control", 15),
                    ("Subsets in the tetrahedral control", 16),
                ],
            ),
            frame(
                "Change the opening or withhold D",
                "Keep the four sources and use opening 1879. Separately return to 1901 and withhold station 34’s mark while leaving every payment funded.",
                "The same non-source stations",
                "The corresponding positive receipts on each opening",
                "Each control yields eight distinct records. With D off every subset of A, B and C occurs.",
                [
                    ("1879, four switches", len(changed["readings"]["masks"])),
                    ("1901, three switches", len(mute["readings"]["masks"])),
                ],
            ),
            frame(
                "Let addressed signals use relays",
                "Place all working stations at different points on a line. Allow each station to forward what it has learned at a later paid appointment.",
                "The same 38 payment books in a model control",
                "All local entry orders retained, proper tick rates free",
                "Every matched transfer can travel at unit speed along the line. The combined front follows the relay schedule. This control allows unused causal opportunities.",
                [
                    (
                        "Matched working payments",
                        yes["addressedSignalLineControl"][
                            "workingIssueAndReceiptPairs"
                        ],
                    ),
                    ("Preserved notebook entries", yes["mechanicsEntries"]),
                ],
            ),
            frame(
                "Check five native sources",
                "Use the ordinary stock-four opening on the complete Level 3 sphere, with its own five installed labels.",
                "Non-source receivers on opening 1477",
                "Their own successful receipts during cold settlement",
                "All 32 groups occur. An ideal three-dimensional front instrument would admit at most 31. Paid tags alone cannot establish physical dimension.",
                [
                    ("Positive receipts", five["readings"]["nonSourceReceipts"]),
                    ("Distinct groups", len(five["readings"]["masks"])),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    path = HERE / "replay.json"
    text = json.dumps(replay(), indent=2) + "\n"
    if args.write:
        path.write_text(text)
    else:
        assert path.read_text() == text
