"""Locally open a pilot marker after its issuer has paid its own counted turn."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
FLIGHT = run_path(str(HERE.parents[3] / "acquire.py"))
MODES = {"F77": ("F", 228), "X77": ("8", 228), "F78": ("F", 231), "closed": ("F", None)}


def capture(mode):
    prefix, threshold = MODES[mode]
    original = FLIGHT["measure"]
    baseline = json.loads(
        gzip.decompress((HERE.parents[3] / "books.json.gz").read_bytes())
    )["14"]

    def mounted(stage, paths, origin, landmarks, loc, reg, words, clock):
        import continuation

        c, p, y, f, o = landmarks
        source = f if prefix == "F" else 8
        reserve = continuation.reserve

        def equip(parent, grants):
            run = reserve(parent, grants)
            if (
                parent is not stage
                or not isinstance(grants, dict)
                or grants.get(loc(y)) != 32
            ):
                return run
            opening = clock(stage, source)[1]
            advance = run.advance

            def visit(limit=-1, reverse=False):
                if (
                    threshold is not None
                    and clock(run, source)[1] - opening >= threshold
                ):
                    run.mask[loc(source)] |= 16
                return advance(limit, reverse)

            run.advance = visit
            return run

        with patch.object(continuation, "reserve", equip):
            return original(stage, paths, origin, landmarks, loc, reg, words, clock)

    with patch.dict(FLIGHT["capture"].__globals__, measure=mounted):
        result = FLIGHT["capture"](14)
    assert result["roster"] == baseline["roster"]
    out = {}
    for guide, group in result["trials"].items():
        for occupied, sample in group.items():
            for name, trial in sample["runs"].items():
                old = baseline["trials"][guide][occupied]["runs"][name]
                assert trial["prior"] == old["prior"]
                assert trial["words"].keys() == old["words"].keys()
                bits = {}
                for h, raw in trial["words"].items():
                    data = bytes.fromhex(raw)
                    assert bytes(w & 127 for w in data) == bytes.fromhex(
                        old["words"][h]
                    )
                    packed = bytearray((len(data) + 7) // 8)
                    for j, w in enumerate(data):
                        packed[j // 8] |= (w >> 7) << (j % 8)
                    bits[h] = packed.hex()
                out[f"{guide}/{occupied}/{name}"] = bits
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mode", choices=MODES)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = json.dumps(capture(args.mode), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / f"mark-{args.mode}.json.gz"
    if args.record:
        packed = gzip.compress(raw, mtime=0)
        with path.open("xb") as dst:
            dst.write(packed)
    assert gzip.decompress(path.read_bytes()) == raw
    print(args.mode, "32 native pilot continuations.")
