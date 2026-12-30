"""Repeat the point drives at ±6 with both side returners left vacant."""

from pathlib import Path
from runpy import run_path
import gzip
import json
from types import FunctionType
import sys


def acquire(guide, level):
    lab = run_path(str(guide / "acquire.py"))

    # The founder's acquisition uses the same native law, mesh, hands, single-flow
    # settlement, independent vacancy at each capture, and separate terminal purchase.
    def control(r):
        if r == 0:
            for side in (-6, 6):
                yield (
                    f"pulse{side:+d}",
                    [4096 * int(j == side) for j in lab["POSITIONS"]],
                )

    fn = lab["acquire"]
    configured = FunctionType(
        fn.__code__, dict(fn.__globals__, programme=control), fn.__name__
    )
    new = configured(level)
    base = json.loads(gzip.decompress((guide / f"level{level}.json.gz").read_bytes()))
    for key in new.keys() - {"cases", "books"}:
        assert json.loads(json.dumps(new[key])) == base[key], key
    return {key: new[key] for key in ("books", "cases")}


if __name__ == "__main__":
    out = Path(__file__).parent
    guide = (
        Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1]
    )
    for level in (3, 202):
        raw = json.dumps(
            acquire(guide, level), sort_keys=True, separators=(",", ":")
        ).encode()
        path = out / f"control{level}.json.gz"
        if not path.exists():
            path.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print("Matched all 8192 no-returner flights at level", level, flush=True)
