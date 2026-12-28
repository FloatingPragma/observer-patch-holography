"""Build the Collider frames from the verified scaled-drive and probe readings."""
import argparse
from fractions import Fraction
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def frame(label, substrate, observer, clock, reading, *values):
    return dict(label=label, substrate=substrate, observer=observer, clock=clock,
                reading=reading, values=[dict(label=k, value=str(v)) for k, v in values])


def replay():
    banks = json.loads((HERE / "readings.json").read_bytes())
    budget = json.loads((HERE / "budget-readings.json").read_bytes())
    budget_contrasts = [budget[key][0] for key in ("3", "sum", "difference")]
    assert [budget[key][1] for key in ("3", "sum", "difference")] == ["1/3", "3/5", "3/5"]
    bank = banks["6264/standard"]
    trials = bank["trials"]
    pure, added, opposed = (trials[name]["60"] for name in ("3", "sum", "difference"))
    contrasts = []
    for name in ("1", "2", "3", "4", "5", "sum", "difference"):
        paired = []
        for witness in ("7", "1"):
            plus, minus = trials[name]["60"]["witnesses"][witness]["receipts"]
            paired.append(plus - minus)
        assert paired[0] == paired[1]
        contrasts.append(paired[0])
    assert all(row["contactScale"] == "3" for row in (pure, added, opposed))
    broadening = Fraction(added["normalizedResponse"]) / Fraction(pure["normalizedResponse"])
    assert broadening == Fraction(9, 5)
    ratio = 5
    assert Fraction((ratio + 1) ** 2, 4 * ratio) == broadening
    witness = pure["witnesses"]["7"]
    assert len(set(witness["endCredits"])) == 1
    narrow = trials["3"]["1"]["firstProbeDifference"]
    assert narrow["flight"] == narrow["payment"] == 1
    assert pure["firstProbeDifference"] is None
    period = json.loads((HERE / "charge_period/readings.json").read_text())
    forecasts = json.loads((HERE / "charge_period/differences.json").read_text())
    blank, funded = [next(k for k, v in period["trials"].items() if v["dose"] == d)
                     for d in (0, 2160)]
    earlier, later = sorted([blank, funded])
    lift = forecasts[earlier + later]
    assert lift["mod2160"] == 0 and abs(lift["integer"]) == 2160
    receipt = period["trials"][funded]["receiptsAt7From2"]
    assert receipt - period["trials"][blank]["receiptsAt7From2"] == 497
    return dict(
        id="spatial-response", title="Can the same mean contact scale give different responses?",
        rows=["OW-01", "OW-20", "OW-23"],
        preparation="Two complete Level 0 openings and both receipt priorities. Each pattern is prepared on two copies by funding its positive or negative sites with positive grants. The scale frames show opening 6264 with standard priority and an equal-funding control at 6267. The funding test uses a fresh opening, 6266.",
        scope="The measured scale refers to differences between neighbouring stations. A physical momentum transfer, the electric current it probes and an onset for a running coupling still need independent calibration.",
        frames=[
            frame("Count receipts at two unfunded witnesses",
                  "Apply five pure spatial patterns in turn at dose 60. For each pattern compare its two funding arms.",
                  "Observers 7 and 1, counting only receipts from station 2",
                  f"On the scale-3 pattern, 7 reads from credit {bank['openingCredits']['7']} through {witness['endCredits'][0]} on each arm.",
                  "Both witnesses record the same five contrasts. A contact calibration on an earlier opening predicts the counts, including the held scale-4 pattern.",
                  ("Pure contact scales", "1, 2, 3, 4, 5"), ("Extra receipts at each witness", ", ".join(map(str, contrasts[:5]))),
                  ("7’s two counts at scale 3", " / ".join(map(str, witness["receipts"])))),
            frame("Mix two scales while keeping their mean fixed",
                  "Compare the pure scale-3 pattern with half the sum and half the difference of the scale-1 and scale-5 patterns. All three have mean contact scale 3.",
                  "Observers 7 and 1, then the working stations pooling paid sides",
                  "7 closes its two sum-pattern books at credit " + str(added["witnesses"]["7"]["endCredits"][0]) +
                  " and its two difference-pattern books at " + str(opposed["witnesses"]["7"]["endCredits"][0]) + ".",
                  "The original narrow and mixed arms use 240 and 480 grants each. At 120 grants per arm on a fresh opening the addressed count changes, while the normalized pooled response stays 1/3 versus 3/5. The pooled contrast measures the effect of probe width.",
                  ("Extra receipts · pure / sum / difference", f"{contrasts[2]} / {contrasts[5]} / {contrasts[6]}"),
                  ("Pooled response · pure / either mixture", f"{pure['normalizedResponse']} / {added['normalizedResponse']}"),
                  ("At 120 grants per arm · extra receipts, pure / sum / difference", " / ".join(map(str, budget_contrasts))),
                  ("Mixture divided by pure", broadening),
                  ("Minimum largest/smallest scale ratio under the calibrated inverse-scale response", ratio)),
            frame("Release a fresh probe after settlement",
                  "On separate copies of both scale-3 arms, release unit probes from 26 and continue until every working station has paid.",
                  "Station 26 and the observers on the probe paths",
                  "The first payment of the first probe after the dose-one exposures",
                  "At dose one, 26 pays different neighbours on the two arms. At dose 60 each probe takes identical paid directions through full coverage, even though 7’s earlier receipt totals differ.",
                  ("Dose one · first payees", " / ".join(map(str, narrow["payees"]))),
                  ("Dose 60 · working stations covered", 38),
                  ("Dose 60 · earlier contrast at 7", contrasts[2])),
            frame("Recover a hidden source dose with one witness [OW-01]",
                  "On five copies of a cleared bank, fund station 28 and release fresh probes from 26 after clearance.",
                  "The 38 stations report their first paid sides. Observer 7 also counts receipts from 2 during the source window.",
                  f"On the blank, 7 stays at credit {period['openingCreditAt7']}. After 2,160 grants, its credit reaches {period['trials'][funded]['finalCreditAt7']}.",
                  "The future directions alone recur after 2,160 grants. Adding one bystander’s receipt count recovers the exact difference on all ten pairs. This measures grants at the known donor. Sharp electric charge on isolated products remains open.",
                  ("Hidden doses tested", "0, 1, 2,159, 2,160 and 2,161"),
                  ("Extra receipts from 2 on the period pair", receipt),
                  ("Difference from late probes alone, modulo 2,160", lift["mod2160"]),
                  ("Difference after pooling the witness count", abs(lift["integer"]))) | {"evidence": "charge_period/PHASE.md"},
        ],
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to check the readings.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    text = json.dumps(replay(), ensure_ascii=False, indent=2) + "\n"
    path = HERE / "replay.json"
    if args.record:
        path.write_text(text)
    assert path.read_text() == text
    print("Verified the spatial response replay.")
