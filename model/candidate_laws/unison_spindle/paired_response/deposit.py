"""Write one compact receipt file per hand from the saved replays and scores."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from .run import HANDS, PIN, SERVICE


def load(path):
    return json.loads(path.read_bytes())


def rows(hand, quiet, challenge, native):
    yield {"collider": PIN, "services": SERVICE, "hand": hand}
    for scope, root in (
        ("native", native / hand),
        ("quiet", quiet),
        ("challenge", challenge),
    ):
        paths = [root / "manifest.json", root / "report.json"]
        if scope != "native":
            paths.append(root / "phase.json")
        yield {
            "scope": scope,
            "sha256": {p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        }
        report = load(root / "report.json")
        for key, row in load(root / "manifest.json").items():
            if scope == "native":
                outcome = report[key]
            else:
                if f"-{hand}-" not in key:
                    continue
                tag, arm = key.split(f"-{hand}-")
                if scope == "quiet":
                    outcome = report["comparisons"][f"{tag}-{arm}"]
                else:
                    outcome = report["rows"][f"{tag}-{arm}"]
                    if arm == "field":
                        outcome["matched"] = report["comparisons"][tag]
            yield {"booking": key, **row, "result": outcome}
        if scope != "native":
            for key, score in load(root / "phase.json").items():
                if f"-{hand}-" in key:
                    yield {"phase": key, **score}


def save(folder, quiet, challenge, native):
    folder.mkdir(parents=True, exist_ok=False)
    for hand in HANDS:
        path = folder / f"{hand}.jsonl"
        with path.open("w", encoding="utf-8", newline="\n") as f:
            for row in rows(hand, quiet, challenge, native):
                print(json.dumps(row, separators=(",", ":"), allow_nan=False), file=f)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("folder", "quiet", "challenge", "native"):
        parser.add_argument(name, type=Path)
    save(**vars(parser.parse_args()))
