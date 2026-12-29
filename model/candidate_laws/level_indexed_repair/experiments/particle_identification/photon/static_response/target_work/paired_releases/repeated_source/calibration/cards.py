"""Render the single-shot detector's calibration and live job readings."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def build():
    report = run_path(str(HERE / "read.py"))["audit"]()
    native = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))

    def early(shot):
        return tuple(int(s == 0) for s in shot["early"])

    def late(shot):
        return tuple(a.count(8) for a in shot["late"])

    shots = [r["shot"] for r in native[:21]]
    assert late(shots[0]) == late(shots[1]) and early(shots[0])[1] != early(shots[1])[1]
    return {
        "id": "single-shot-release-sites",
        "rows": ["OW-07", "OW-16", "OW-31"],
        "title": "Where did two grants enter on this one shot?",
        "preparation": "Calibrate six occupied catchers with known individual grants. Each catcher reports the price of completing three jobs. Put two unknown grants into the prepared ring together.",
        "scope": "The science source can change between shots. The inference assumes two grants, six known input homes and a supplied early appointment. Exchange phase and binding energy need independent readings.",
        "frames": [
            {
                "label": "Ask the catchers to calibrate the ring",
                "substrate": "Admit 13 known single grants in sequence. Steer to the desired response with at most six more, then verify it with a different 18-grant sequence that restores the response.",
                "observer": "Only the address of the catcher with the lower bill chooses the next calibration. Every unknown source pair also gets a trial with exactly the same books before release.",
                "clock": "Receipts and paid jobs on the six catchers’ own books.",
                "reading": "Each distinct 13-address word selects one of the possible commissioned responses.",
                "values": [
                    {"label": "Distinguishable calibrated responses", "value": "320"},
                    {
                        "label": "Continuous native enrollments",
                        "value": str(report["enrollments"]),
                    },
                ],
            },
            {
                "label": "Read the early job",
                "substrate": "Release twice at home 0, or once at home 0 and once at home 1. Offer the outward job before clearing the rest of the ring.",
                "observer": "Catcher 33358343 reports whether it could pay. Both preparations then return the same six final bills.",
                "clock": "The early offer precedes the finishing jobs in this catcher's own record.",
                "reading": "The early job distinguishes a pair whose final work readings coincide.",
                "values": [
                    {
                        "label": "Early job on double release",
                        "value": "paid" if early(shots[0])[1] else "refused",
                    },
                    {
                        "label": "Early job on split release",
                        "value": "paid" if early(shots[1])[1] else "refused",
                    },
                ],
            },
            {
                "label": "Withhold both source labels",
                "substrate": "Test every unordered pair of the six inputs, including two at the same home.",
                "observer": "Pool the six early answers and final prices from this shot. Withhold the source records and opening.",
                "clock": "One science event follows the completed confirmation and precedes its six finishing reports.",
                "reading": "Both reports together identify the unknown pair on its first trial. Each report alone leaves ambiguity. When admission is late, sources (0, 3) mimic timely (3, 5).",
                "values": [
                    {
                        "label": "Early / final patterns alone",
                        "value": f"{len(set(map(early, shots)))} / {len(set(map(late, shots)))}",
                    },
                    {
                        "label": "Pairs identified together",
                        "value": str(report["pairs"]) + " / 21",
                    },
                ],
            },
        ],
    }


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--write"])
    dest = HERE / "replay.json"
    deck = build()
    if sys.argv[1:]:
        dest.write_text(json.dumps(deck, indent=2, ensure_ascii=False) + "\n")
    assert json.loads(dest.read_text()) == deck
