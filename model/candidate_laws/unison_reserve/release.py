"""Keep the full per-booking records with the Collider pin and observer receipts."""

from pathlib import Path
import json
from hashlib import sha256
import sys
import numpy as np
from ..unison_loom.circuit_work.release import collider, compare, save, load, PIN
from .law import require, settle
from .measure import read


def bookings():
    for extra in (0, 2):
        for r in (0, 1):
            for seed in range(31900000, 31900064):
                yield dict(level=0, seed=seed, limit=1, extra=extra, repeat=r)
    for level in (0, 1):
        for i in range(16):
            yield dict(
                level=level,
                seed=31910000 + level * 1000 + i,
                limit=10 * 4**level,
                extra=0,
                repeat=None,
            )


def row(case, service, directory, check):
    original = settle(**case, service=service)
    other = settle(**case, reverse=True)
    compare(original, other, hands=True)
    if check:
        files = {f.name: sha256(f.read_bytes()).hexdigest() for f in directory.iterdir()}
    else:
        files = save(original, directory)
    sample = load(directory)
    compare(original, sample, hands=True)
    D = case["limit"]
    W = 2 * ((D + 2) // 3 + D) - 1 + case["extra"]
    r = read(sample, D, W, case["repeat"] is not None)
    if case["repeat"] is not None:
        require(r["endpoint"] == -1 - case["repeat"], "wrong circuit")
    return dict(case=case, files=files, **r)


def run(root, ld=None):
    if ld is None:
        from contextlib import nullcontext

        context = nullcontext()
        saved = json.loads((root / "manifest.json").read_bytes())
        require(
            saved["kernel"] == PIN
            and saved["law"] == "Unison Reserve"
            and [r["case"] for r in saved["results"]] == list(bookings()),
            "different experiment",
        )
    else:
        root.mkdir()
        context = collider(ld)
    results = []
    with context as service:
        for i, case in enumerate(bookings()):
            current = row(case, service, root / str(i), ld is None)
            if ld is None:
                require(saved["results"][i] == current, "different record")
            results.append(current)
            if (i + 1) % 32 == 0:
                print(i + 1, case, flush=True)
    if ld is not None:
        report = dict(kernel=PIN, law="Unison Reserve", numpy=np.__version__, results=results)
        (root / "manifest.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8", newline="\n"
        )
    print(sha256((root / "manifest.json").read_bytes()).hexdigest())


if __name__ == "__main__":
    print("Unison Reserve. The final law remains open.")
    run(Path(sys.argv[1]), Path(sys.argv[2]) if len(sys.argv) > 2 else None)
