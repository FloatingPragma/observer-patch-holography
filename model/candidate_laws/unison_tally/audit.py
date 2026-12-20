"""Read the sealed deliveries of the two named observers."""

from argparse import ArgumentParser
from pathlib import Path
from collections import Counter
import json
from hashlib import sha256
from ..unison import observer
from ..unison_loom.circuit_work.release import load, PIN
from .release import PANELS, bookings, label
from .meters import require
from .observe import observe, challenge
from . import free, impact, fields, scale


def read(info, table, instrument):
    lab = table["lab"]
    view = observe(info, lab, impact=instrument)
    if view is None:
        return dict(short=True)
    tracker = impact.track if instrument else free.track
    tight, examples = tracker(view)
    wide, _ = tracker(view, edges=False)
    scrambled = challenge(info, lab, impact=instrument)
    other = observe(info, scrambled, impact=instrument)
    require(tracker(other) == (tight, examples), "layout or display dependence")
    result = dict(strict=tight, site=wide, examples=examples)
    if instrument:
        counts = Counter()
        issues = []
        for x in examples:
            summary, misses = scale.analyze(x)
            counts.update(summary)
            if misses:
                issues.append((x["start"], misses))
        result.update(
            meter=counts, exceptions=issues, electric=fields.field(info, table)
        )
    else:
        results, terms = fields.evaluate(info, table)
        result.update(electric=results, turns=terms)
    return result


def panel_report(root, panel):
    summaries = {}
    for hand in ("spindle", "loom"):
        dest = root / hand
        payload = (dest / "manifest.json").read_bytes()
        manifest = json.loads(payload)
        require(
            manifest["hand"] == hand
            and manifest["law"] == label(panel)
            and manifest["kernel"] == PIN,
            "origin",
        )
        print(hand, sha256(payload).hexdigest())
        outputs = {}
        for (name, (level, seed, side)), row in zip(
            bookings(panel), manifest["releases"], strict=True
        ):
            path = dest / name
            require(
                row["name"] == name
                and row["files"]
                == {p.name: sha256(p.read_bytes()).hexdigest() for p in path.iterdir()},
                "archive",
            )
            sample = load(path)
            require(
                sample[0]["level"] == level and sample[0]["seed"] == seed, "booking"
            )
            n = len(sample[0]["faces"])
            receipts = []
            for who in (0, n - 1):
                info, tab, _, receipt = observer.delivered(
                    *sample, who=who, corner_bundle=True
                )
                receipts.append(receipt)
                # Read independently from opposite deliveries across the hand control.
                if (who == 0) == (hand == "spindle"):
                    outputs[name] = read(info, tab, side is not None)
                del tab
            require(
                receipts == row["receipts"]
                and receipts[0]["active_sha256"] == receipts[1]["active_sha256"],
                "delivery",
            )
            del sample
        summaries[hand] = outputs
    require(summaries["spindle"] == summaries["loom"], "different hands")
    for level in sorted(set(k for k, _ in PANELS[panel])):
        records = [v for k, v in outputs.items() if k.startswith(f"L{level}-")]
        good = [v for v in records if not v.get("short")]
        print("level", level, "short", len(records) - len(good))
        for key in ("site", "strict", "meter", "turns"):
            counts = Counter()
            for v in good:
                counts.update(v.get(key, {}))
            if counts:
                print(key, dict(counts))
        if good and panel.startswith("free"):
            for rival in good[0]["electric"]:
                parts = [v["electric"][rival] for v in good]
                print(
                    rival,
                    [round(float(fields.describe([r])["gain"]), 2) for r in parts],
                    fields.describe(parts),
                )
    return outputs


if __name__ == "__main__":
    cmd = ArgumentParser()
    cmd.add_argument("panel", choices=list(PANELS))
    cmd.add_argument("root", type=Path)
    args = cmd.parse_args()
    print(label(args.panel) + ". The final law remains open.")
    outputs = panel_report(args.root, args.panel)
    (args.root / "report.json").write_text(
        json.dumps(outputs, indent=2, allow_nan=False) + "\n",
        encoding="utf-8",
        newline="\n",
    )
