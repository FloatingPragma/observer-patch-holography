"""Build the held-target Collider frames from both endpoints' local tickets."""

import argparse
import json
from pathlib import Path
import runpy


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
    reader = runpy.run_path(str(HERE / "read.py"))
    scores = reader["read"]()
    guides = reader["book"](HERE / "books.json.gz")["guides"]
    s, u, t, _, w = guides[0][:5]
    vacant, resident = (scores[f"0/0/{rest}/U/0"] for rest in (0, 1))
    assert vacant["firstU"] == [t] and resident["firstU"] == [s, t]
    responsive = []
    downstream = []
    for i in range(len(guides)):
        for priority in (0, 1):
            for orientation in ("U", "B"):
                for dose in (0, 1, 4):
                    empty, full = (
                        scores[f"{i}/{priority}/{r}/{orientation}/{dose}"]
                        for r in (0, 1)
                    )
                    if dose == 4:
                        if empty["TfromU"] != full["TfromU"]:
                            assert [empty["TfromU"], full["TfromU"]] == [1, 2]
                            responsive.append(i)
                        else:
                            assert empty["T"] == full["T"]
                        if empty["W"] != full["W"]:
                            assert [empty["Wreceipts"], full["Wreceipts"]] == [1, 3]
                            downstream.append(i)
                    else:
                        assert empty["T"] == full["T"]
    assert responsive == [i for i in range(5) for _ in range(4)]
    assert downstream == [i for i in (2, 3) for _ in range(4)]
    assert {reader["q"][guides[i][0]] for i in downstream} == {1, 2}
    empty, full = (scores[f"0/0/{rest}/U/4"] for rest in (0, 1))
    clocks = [
        [
            credit
            for direction, payer, credit in arm["T"]
            if direction == "in" and payer == u
        ]
        for arm in (empty, full)
    ]
    return dict(
        id="held-target",
        title="When can a paid probe distinguish a resting preparation?",
        rows=["OW-01", "OW-20"],
        preparation="On six prepared Level 202 guides leave S vacant or give it one resident. Fund S and X equally in both arms. When U has received once from each, let T send zero, one or four payments and then resume ordinary service.",
        scope="T distinguishes the preparations on five of six guides. At a further receiver two guides of opposite calibrated signs give the same count change. The response resolves the prepared holding and door difference. A sign-dependent electric force remains open.",
        frames=[
            frame(
                "Match U’s second receipt",
                "Compare S vacant with S occupied. Three grants each at S and X let U receive one payment from each. T has yet to pay.",
                f"U ({u}) and T ({t}) on the first guide",
                "U · receipt 2. T · receipt 0.",
                "On separate price challenges, the extra unit and the calibrated signed difference both lie at U. With no probe, U’s next payments distinguish the preparations, but T receives once from U in both.",
                [
                    ("U’s first payees · S vacant", vacant["firstU"]),
                    ("U’s first payees · S occupied", resident["firstU"]),
                ],
            ),
            frame(
                "Send four payments and listen at T",
                "Hold other payers while T uses five grants to issue four consecutive payments, the first toward U. Release the holds and count arrivals from U.",
                f"T ({t}) listening to U ({u})",
                "T sends at credit 0 and reads each later arrival on its own receipt clock.",
                "With S initially occupied, T hears from U again on its third receipt. With S vacant, only its first receipt comes from U. A single-payment pulse leaves T’s complete follow-up book identical in the two arms.",
                [
                    ("Credits of returns from U · S vacant", clocks[0]),
                    ("Credits of returns from U · S occupied", clocks[1]),
                    (
                        "Ordinary issues by T · vacant / occupied",
                        [empty["Tissues"], full["Tissues"]],
                    ),
                ],
            ),
            frame(
                "Change the guide and turn the launch",
                "Compare both receiving priorities on each guide, aiming T first at U or first at its other neighbour B. Match each pulse with an unpulsed opening at that setting.",
                f"T and downstream W (first guide, {w})",
                "Each station counts from the held launch to its own last recorded entry before clearance.",
                "T hears a second payment from U on five guides. On the sixth its entire book agrees between preparations. W receives three payments instead of one on two guides of opposite calibrated signs. On the first guide W’s book agrees.",
                [
                    (
                        "Four-payment comparisons resolved at T",
                        f"{len(responsive)} of 24",
                    ),
                    (
                        "Four-payment comparisons resolved at W",
                        f"{len(downstream)} of 24",
                    ),
                    ("Native exposures", len(scores)),
                ],
            ),
        ],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions to check the tickets")
    raw = json.dumps(replay(), indent=2, ensure_ascii=False) + "\n"
    output = HERE / "replay.json"
    if args.record:
        output.write_text(raw)
    if raw != output.read_text():
        raise SystemExit("The held-target replay differs from its observer records")
    print("Three held-target Collider frames match 144 exposures.")
