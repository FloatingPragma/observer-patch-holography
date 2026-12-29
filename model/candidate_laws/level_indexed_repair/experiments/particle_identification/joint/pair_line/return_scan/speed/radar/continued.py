"""Test whether W can itself pay a later arrival at the science inlet."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CHECK = run_path(str(HERE / "read.py"))
W, S, H = CHECK["W"], CHECK["P"][-2], CHECK["g"]["T16"][-2]


def verify(raw, original):
    for sense in (-1, 1):
        seen = []
        for source in ("mirror", "blocked"):
            key = f"{sense}/16/{source}/both/0"
            row = raw[key]
            paid, heard = CHECK["unpack"](row)
            first = original[key]
            last = max(t for v in first["words"].values() for t, _ in v)
            assert {
                k: [part for part in val if part[0] <= last]
                for k, val in row["words"].items()
                if val[0][0] <= last
            } == first["words"]
            after = [(u, v) for t, u, v in paid if t > last]
            assert (W, S) in after and (S, W) in after
            assert sum(u == W for u, _ in after) == 1
            foreign = [(u, v) for u, v in after if v == S and u != W]
            assert foreign == ([(CHECK["P"][-3], S)] if source == "mirror" else [])
            seen.append(row["words"][str(W)])
            assert [u for _, u, v in heard if v == W] == [H, S]
        assert seen[0] == seen[1]


def native(width):
    o = run_path(str(HERE / "acquire.py"))
    return {
        f"{s}/16/{c}/both/0": o["shot"](width, s, 16, c, "both", 0, receipts=2)
        for s in (-1, 1)
        for c in ("mirror", "blocked")
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--native"]):
        raise SystemExit(
            "Use assertions; --native reruns both collars; --record creates a missing archive."
        )
    path = HERE / "continued.json.gz"
    if sys.argv[1:]:

        def records(width):
            return json.dumps(
                native(width), sort_keys=True, separators=(",", ":")
            ).encode()

        expanded = records(8)
        assert records(9) == expanded
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(expanded, mtime=0))
        assert gzip.decompress(path.read_bytes()) == expanded
    verify(CHECK["load"](path), CHECK["load"](HERE / "books.json.gz"))
    print(
        "The whole W page through receipt two is identical for reflection and blocked pilot."
    )
