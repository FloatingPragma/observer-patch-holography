"""Generate and validate the fixed paired panel with the full Collider laws."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from model.candidate_laws.unison_spindle.separated_charge import measure, replay

KEYS = [f"L2-{s}" for s in range(39131002, 39514003, 1000)]


def receive(base, key):
    folder = base / "records" / key
    info, tape, signs, receipts = measure.loom.receive(folder)
    booking = json.loads((folder / "home.json").read_bytes())
    if (
        info["level"] != 2
        or f'L2-{booking["seed"]}' != key
        or [r["receiver"] for r in receipts] != [0, 319]
    ):
        raise ValueError("wrong booking or receiver")
    files = {
        f: sha256((folder / f).read_bytes()).hexdigest()
        for f in measure.trial_booking.FILES
    }
    return dict(files=files, receipts=receipts), (info, tape, signs)


def generate(root, ldc, workers):
    rev = subprocess.check_output(
        ["git", "-C", ldc, "rev-parse", "HEAD"], text=True
    ).strip()
    if rev != replay.REVISION:
        raise ValueError("different kernel")
    subprocess.run(
        ["git", "-C", ldc, "diff", "--exit-code", "HEAD", "--", "tools", "docs/kernel"],
        check=True,
    )
    root.mkdir(exist_ok=False, parents=True)
    for arm in measure.HANDS:
        base = root / arm

        def launch(key):
            folder = base / "records" / key
            subprocess.run(
                [
                    "node",
                    ldc / "tools/unison.mjs",
                    "run",
                    arm,
                    "2",
                    key.split("-")[1],
                    "--out",
                    folder,
                ],
                check=True,
                stdout=subprocess.DEVNULL,
            )
            return key, receive(base, key)[0]

        with ThreadPoolExecutor(max_workers=workers) as pool:
            rows = dict(pool.map(launch, KEYS))
        (base / "manifest.json").write_bytes(
            (json.dumps(rows, indent=2) + "\n").encode()
        )
    return pins(root)


def pins(root):
    return {
        arm: sha256((root / arm / "manifest.json").read_bytes()).hexdigest()
        for arm in measure.HANDS
    }


def deliveries(root, expected):
    if pins(root) != expected:
        raise ValueError("different manifest")
    ledgers = {
        h: json.loads((root / h / "manifest.json").read_bytes()) for h in measure.HANDS
    }
    if not all(list(book) == KEYS for book in ledgers.values()):
        raise ValueError("incomplete panel")
    for key in KEYS:
        pair = []
        for h in measure.HANDS:
            row, content = receive(root / h, key)
            if row != ledgers[h][key]:
                raise ValueError("different delivery")
            pair.append(content)
        yield key, pair


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("ldc", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    print(json.dumps(generate(args.root, args.ldc, args.workers), indent=2))
