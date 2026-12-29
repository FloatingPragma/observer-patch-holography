"""Replay the two-word assignment and the exact equal-word control."""

import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent


def v(label, value):
    return {"label": label, "value": str(value)}


def build():
    samples, _, _, tags, control, examples = runpy.run_path(str(HERE / "read.py"))[
        "audit"
    ]()
    prefix, gap, extra = examples[1]
    return {
        "id": "spatial-band-tag",
        "title": "Which optical band can two radial taps identify?",
        "rows": ["OW-31"],
        "preparation": "Shift the drive and vary a common tap gain. Send two spatial readings first, followed by the independent energy readings. Withhold the drive key.",
        "scope": "The tag is calibrated for four single-drive chamber outputs. A different gain at one tap or a two-frequency preparation can change its interpretation. Event-by-event absorbed energy remains open.",
        "frames": [
            {
                "label": "Open only two words",
                "substrate": "Compare the s amplitude at radial bin 320 to the reference at bin 8, allowing one count of uncertainty in both readings.",
                "observer": "Ada and Bea assign a band before either opens the spatial-gradient and radial-population words.",
                "clock": "Each notebook is truncated at its own word-two completion. The energy words arrive later.",
                "reading": "All 16 drive settings agree with the later energy assignment and the withheld source key.",
                "values": [
                    v("Correct settings", f"{len(tags)} / 16"),
                    v("Enrolled bands", len(samples)),
                ],
            },
            {
                "label": "Change one tap gain",
                "substrate": "Raise only the far tap gain by 10% on a sixth-level drive. Keep the energy readout fixed.",
                "observer": "The spatial tag and the independent spatial energy now point to different enrolled bands.",
                "clock": "The same two tap words precede the work of receiving the energy message.",
                "reading": "A common gain can vary across trials. A relative change between the taps can misidentify the drive.",
                "values": [
                    v("Two-tap assignment", control[0]),
                    v("Independent energy assignment", control[1]),
                ],
            },
            {
                "label": "Make two words identical",
                "substrate": "Combine two coherent frequency outputs and tune one common gain to reproduce the higher-band tap readings.",
                "observer": "Both preparations give exactly the same first two words. A withheld third tap and the energy both separate the outputs.",
                "clock": "The extra tap is the fifth word of the two-tone receiver's notebook.",
                "reading": "A two-tap tag alone cannot certify a single-band preparation.",
                "values": [
                    v("Identical two words", ", ".join(map(str, prefix))),
                    v(
                        "Third tap, single / two-tone",
                        f"{samples['higher'][5]} / {extra[0]}",
                    ),
                ],
            },
        ],
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    deck = build()
    path = HERE / "replay.json"
    if args.check:
        assert deck == json.loads(path.read_bytes())
    else:
        path.write_text(json.dumps(deck, ensure_ascii=False, indent=2) + "\n")
