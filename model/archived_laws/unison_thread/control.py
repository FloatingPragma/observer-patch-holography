"""Two actual kernels on one opening. Compare independently sealed deliveries."""

from pathlib import Path
import json
import sys

import numpy as np

from ..unison_shuttle import records, run as baseline
from . import run

SEED = 1503001
KEY = f"L3-{SEED}"
OLD = f"shuttle/{KEY}/quiet"


def measure(root):
    src = root / "manifest.json"
    pin = json.loads(src.read_bytes())
    assert pin["collider"] == run.booking.KERNEL
    assert pin["kernel_sha256"] == run.KERNEL_HASH
    info, tape, hands, seals = records.receive(root, OLD, pin["cases"][OLD])
    panel = run.HERE / "phase"
    for receiver in (0, 1279):
        new, other, signs, matches = run.receive(KEY, receiver, panel)
        assert info == new and tape.keys() == other.keys()
        for field in tape:
            np.testing.assert_array_equal(tape[field], other[field], strict=True)
        for a, b in zip(seals, matches, strict=True):
            for name in ("receiver", "last_repair", "last_receipt", "seal"):
                assert a[name] == b[name]
    old = hands != 0
    kept = signs != 0
    assert (old | ~kept).all()
    assert (old & ~kept).any() and (hands[kept] != signs[kept]).any()
    return dict(
        plan=run.booking.digest(run.HERE / "CONTROL_PLAN.md"),
        shuttle=pin["cases"][OLD],
        shuttle_seals=seals,
        thread_manifest=run.booking.digest(panel / "manifest.json"),
        equal={key: int(field.size) for key, field in tape.items()},
        common=int(kept.sum()),
        removed=int((old & ~kept).sum()),
        different=int((hands[kept] != signs[kept]).sum()),
    )


if __name__ == "__main__":
    directory = Path(sys.argv[1])
    if len(sys.argv) > 2:
        baseline.run(
            Path(sys.argv[2]),
            directory,
            [(3, SEED)],
            policies=("shuttle",),
            settings=("quiet",),
        )
    result = measure(directory)
    print(json.dumps(result, indent=1, allow_nan=False))
