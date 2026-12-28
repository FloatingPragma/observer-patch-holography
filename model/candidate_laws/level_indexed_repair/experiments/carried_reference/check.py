"""Verify timed payer reports, their causal delivery and independent funding histories."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [str(LAW / "experiments/matter_clock"), str(LAW / "observer_trials")]
import tickets  # noqa: E402
from turn import BOOKS, analyze, digest  # noqa: E402


def bit(mark):
    """The calibrated source turn ends on 136's second side-2 marker at 1700."""
    return int(mark >= 1700)


def verify(raw, reference):
    prior = analyze(reference)  # both full forward and backward lineage checks
    by_source = {}
    for source, pairs in raw.items():
        by_source[source] = arms = {}
        for name in ("withheld", "localGrant"):
            contacts, turns = [], None
            for sender, records in pairs.items():
                r = records[name]
                assert r["source"] == int(source) and r["payer"] == int(sender)
                assert r["originalBooksSHA256"] == digest(reference[name])
                contacts.extend(r["contacts"])
                if turns is None:
                    turns = r["sourceDoors"]
                assert turns == r["sourceDoors"]
            if source == "136":
                assert [(e["credit"], e["side"], e["ordinal"]) for e in turns] == [
                    (1697, 2, 567),
                    (1698, 0, 567),
                    (1699, 1, 568),
                    (1700, 2, 568),
                ]
            contacts.sort(key=lambda v: v["at72"])
            assert [e["at72"] for e in contacts] == [1740, 1741, 1742]
            first = contacts[0]
            echo = pairs["49"][name]["echo"]
            # First contact is 49->72, followed by 72->49. The last
            # report 49 received back equals 72's maximum at its first receipt.
            assert first["payer"] == 49 and first["ordinal"] == 605
            assert (echo["credit"], echo["entry"]) == (1811, 3624)
            assert prior["originalAt49"][1:3] == [echo["entry"], echo["credit"]]
            retained = echo["retained"]
            assert retained == first["report"]
            owned = []
            for e in contacts:
                assert e["payerEntry"] == e["lastPayerReceiptEntry"] + 1
                retained = max(retained, e["report"])
                owned.append(retained)
            arms[name] = dict(
                incoming=[e["report"] for e in contacts],
                retained=owned,
                contacts=contacts,
            )
    assert by_source["136"]["withheld"]["retained"] == [1697, 1700, 1700]
    assert by_source["136"]["localGrant"]["retained"] == [1697, 1697, 1699]
    for arm in by_source["0"].values():
        assert arm["retained"] == arm["incoming"] == [1953] * 3

    single_payer = []
    source_funding = {}
    score = []
    for name, sources in (("withheld", [49]), ("localGrant", [49, 72])):
        owner = {49: "original", 72: "reference"}
        annotated, at136, at72 = [], [], {}
        for source in sources:
            tr = tickets.follow(
                dict(local=reference[name], grants=sources), reference["sink"], source
            )
            assert tr["end"] == "collection"
            for leg in tr["route"]:
                r = leg["receipt"]
                if r and r["site"] == 136 and 1698 <= r["credit"] <= 1700:
                    at136.append([r["credit"], owner[source]])
                if r and r["site"] == 72:
                    at72[r["credit"]] = (owner[source], list(r["ticket"]), r["version"])
        source_funding[name] = sorted(at136)
        for e in by_source["136"][name]["contacts"][1:]:
            actual, ticket, version = at72[e["at72"]]
            assert (
                ticket == [e["payer"], e["side"], e["ordinal"]]
                and version == e["entry72"]
            )
            prediction = "original" if bit(e["report"]) else "reference"
            assert prediction == actual
            annotated.append(
                dict(
                    credit=e["at72"],
                    observedBit=bit(e["report"]),
                    forecast=prediction,
                    fromCompleteTrace=actual,
                )
            )
        score.append(annotated)
        e = next(e for e in by_source["136"][name]["contacts"] if e["payer"] == 51)
        assert (e["payerCredit"], e["payerEntry"], e["side"], e["ordinal"]) == (
            1738,
            3479,
            2,
            581,
        )
        rec = reference[name]["51"]
        start = rec["credit"] + rec["debit"]
        words = bytes.fromhex(rec["words"])[: e["payerEntry"] - start]
        assert start == 3477 and words.hex() == "fcfa"
        assert (
            rec["priority"][words[0] % 8 - 3] == 72 and rec["near"][words[1] % 8] == 72
        )
        single_payer.append(
            dict(
                arm=name,
                commonCutEntry=start,
                subsequentWords=words.hex(),
                issue=e,
                forecast="original" if bit(e["report"]) else "reference",
            )
        )
    assert source_funding == {
        "withheld": [[1698, "original"], [1699, "original"], [1700, "original"]],
        "localGrant": [[1698, "original"], [1699, "reference"], [1700, "original"]],
    }
    return dict(
        turnBooksSHA256=sha256(BOOKS.read_bytes()).hexdigest(),
        stamps=by_source,
        matched51=single_payer,
        sourceFunding=source_funding,
        scoredReturns=score,
    )


def replay(data):
    stamps = data["stamps"]["136"]
    common = stamps["withheld"]["contacts"][0]
    before = data["matched51"][0]["issue"]
    after = data["matched51"][1]["issue"]

    def frame(label, what, who, clock, reading, **values):
        return dict(
            label=label,
            substrate=what,
            observer=who,
            clock=clock,
            reading=reading,
            values=[dict(label=k, value=str(v)) for k, v in values.items()],
        )

    return dict(
        id="carried-reference",
        title="A clock report identifies who paid",
        rows=["OW-03"],
        preparation="Use the two grant-15 flights on the bounded Level 202 bank. Compare a turn at 136 with the outstanding original and an optional second unit released at 72.",
        scope="One bit distinguishes the two registered source histories at the same payment. The measured turn belongs to a reference station. A material oscillator remains open.",
        frames=[
            frame(
                "Set the reference",
                "136 pays 177 twice through the same physical side, with two other doors in between.",
                "Station 136 and its three payees",
                "136 credits 1697 to 1700 · entries 3397 to 3403",
                "The arrival of mark 1700 certifies one completed reference turn.",
                **{"Side-2 ordinals": "567 to 568"},
            ),
            frame(
                "Check the common opening",
                "49 pays 72. The original immediately returns to 49 before the arms diverge.",
                "Stations 49 and 72",
                f"72 credit {common['at72']}, entry {common['entry72']} · 49 return credit 1811",
                "The outgoing and returning reports agree on the mark previously available at 72.",
                **{"136 mark": common["report"]},
            ),
            frame(
                "Read one unchanged payment",
                "With the extra grant withheld, 51 receives from 72 and pays the original back through door 2.",
                "Station 51",
                "51 credit 1738 · receipt entry 3478, issue entry 3479",
                "51 already has the completed-turn report when it issues the ticket.",
                **{
                    "Working ticket": "51 / 2 / 581",
                    "136 mark": before["report"],
                    "Receipt at 72": before["at72"],
                },
            ),
            frame(
                "Add the local reference",
                "With the extra unit at 72, the same compact entries and the same ticket at 51 now belong to that reference.",
                "Station 51",
                "51 credit 1738 · receipt entry 3478, issue entry 3479",
                "The completed-turn report has not reached 51. Its own two compact entries still read fc fa.",
                **{
                    "Working ticket": "51 / 2 / 581",
                    "136 mark": after["report"],
                    "Receipt at 72": after["at72"],
                },
            ),
            frame(
                "Check both returning units",
                "The incoming payers at 72 also date the other return. Complete reverse traces verify the sources.",
                "Payers 51 and 103, compared with the two receipts at 72",
                "72 credits 1741 and 1742 in each arm",
                "Both original returns carry 1700. The two reference returns carry 1697 and 1699. As a placement control, reports of 0 stay at 1953 throughout.",
                **{
                    "Matched original returns": "2 of 2",
                    "Matched reference returns": "2 of 2",
                    "Control at 0": "Equal in both arms",
                },
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = json.loads((HERE / "reports.json").read_text())
    reference = json.loads(gzip.decompress(BOOKS.read_bytes()))
    evidence = verify(raw, reference)
    for name, obj in (("readings.json", evidence), ("replay.json", replay(evidence))):
        payload = json.dumps(obj, indent=2, ensure_ascii=False) + "\n"
        if args.write:
            (HERE / name).write_text(payload)
        else:
            assert (HERE / name).read_text() == payload, name
    print(
        "Four source readings, two independently verified trajectories, one identical compact book, and one insensitive clock placement."
    )
