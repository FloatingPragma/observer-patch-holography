"""Rebuild the gallery from the closed-turn and held-launch books."""

import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
inspect = run_path(str(HERE / "read.py"))["inspect"]


def frame(label, substrate, observer, clock, reading, values):
    return {
        "label": label,
        "substrate": substrate,
        "observer": observer,
        "clock": clock,
        "reading": reading,
        "values": [{"label": name, "value": value} for name, value in values],
        "evidence": "README.md",
    }


def pair(panel):
    return " / ".join(f"{float(v):+.2f}" for v in panel[2:])


def cards():
    complete, patch = (inspect(level) for level in (3, 202))
    bids = [complete[r][0] for r in (3, 4, 6)]
    assert bids == [patch[r][0] for r in (3, 4, 6)]
    return {
        "id": "two-source-spatial-modes",
        "rows": ["OW-31"],
        "title": "Move two returners and measure a standing work pattern",
        "preparation": "On a 31-station guide a resident at either source's side neighbour can pay work back into the line. Launch one grant at a time and retain the working doors reached at clearance. Use a complete Level 3 sphere and a bounded Level 202 patch.",
        "scope": "Native static work per admitted grant. Identifying the same modes by their free frequencies and spectroscopic energies remains open.",
        "frames": [
            frame(
                "Try eight ways to move the same input work",
                "Compare a flat demand with a demand that rises on the right and falls on the left. Try moving more input from the left tip to the right.",
                "All 31 stations report the work on each door. The two side residents must also complete their turns.",
                "Each station closes on its counted local receipts and issues. All working doors recover their openings on a winning bid.",
                "Both mounts give the same unique winning bids. A zero bid means the signed work and source profiles coincide.",
                [
                    ("Returners at ±" + str(r), f"{k:+d} extra grants moved")
                    for r, k in zip((3, 4, 6), bids, strict=True)
                ],
            ),
            frame(
                "Launch at only one source",
                "On independent copies, send all 4,096 grants to the left source or all to the right. Keep the other source available to return work.",
                "Weight each station's paid jobs divided by three by the odd spatial profile oriented towards the launch, then subtract the input of 4,096.",
                "The stations tally their own jobs as the launches clear. A partial last turn contributes a bounded residue.",
                "On the complete sphere the two outside spacings give opposite signs even without a standing pattern in the input.",
                [
                    (f"±{r} · left / right launch", pair(complete[r][1][1]))
                    for r in (3, 4, 6)
                ],
            ),
            frame(
                "Repeat on a Level 202 patch",
                "Place the same contact layout in a bounded Level 202 opening and repeat the single-source launches.",
                "The local transfer books again distinguish the two sides of the threshold. At the threshold the point launch is within its finite-turn error.",
                "All values are sums of local job counts. The ±4 equality is resolved by the restored-door trial.",
                "Ordinary repair supports one sub-unit spatial cost at ±3 and two at ±6 under these boundary conditions.",
                [
                    (f"±{r} · left / right launch", pair(patch[r][1][1]))
                    for r in (3, 4, 6)
                ],
            ),
        ],
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing deck.")
    target = HERE / "replay.json"
    deck = cards()
    if sys.argv[1:] and not target.exists():
        target.write_text(json.dumps(deck, indent=2, ensure_ascii=False) + "\n")
    assert json.loads(target.read_text()) == deck
    print("Both mounts reproduce the closed-turn bids and the two held point drives.")
