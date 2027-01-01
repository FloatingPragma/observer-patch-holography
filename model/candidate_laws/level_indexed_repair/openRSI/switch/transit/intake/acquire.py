"""Rerun the A purchase with one transfer and one extra grant at each buyer separately."""

from gzip import GzipFile, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LOOPS = HERE.parents[3] / "experiments/tidal_shape/loops"
NATIVE = run_path(str(LOOPS / "listener_native.py"))
ARM = run_path(str(LOOPS / "source.py"))["A"]


def purchase(reverse):
    plan = {
        str(v): ((46, 14, 1), (None, v, 1))
        for v in (0, 5, 12, 14, 25, 27, 29, 31, 44, 46, 50, 71)
    }
    return NATIVE["record"](
        reverse, False, readers=(110, 83), transfers=plan, arms=(ARM,)
    )[ARM]


def main():
    trial = purchase(False)
    assert trial == purchase(True)
    # No passive timestamp is required for the signed-book comparison.
    for case in trial.values():
        case.pop("front")
    raw = json.dumps(trial, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "all.json.gz"
    if sys.argv[1:] and not path.exists():
        with (
            path.open("xb") as f,
            GzipFile(filename="", fileobj=f, mode="wb", mtime=0) as z,
        ):
            z.write(raw)
    assert decompress(path.read_bytes()) == raw
    print(
        "Both service orders match.",
        sum(len(case["words"]) for case in trial.values()),
        "books.",
        sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    main()
