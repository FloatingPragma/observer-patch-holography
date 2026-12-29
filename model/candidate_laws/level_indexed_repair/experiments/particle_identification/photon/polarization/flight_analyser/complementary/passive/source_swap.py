"""Move the four source inks between the same four donors; replay the paid books."""

from collections import defaultdict
from itertools import permutations
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
MASKS, PAIRS = READ["MASKS"], READ["PAIRS"]
ORIGINAL, SWAP = (1, 2, 4, 8), (4, 2, 1, 8)


def cases():
    for inks in permutations(ORIGINAL):
        for ref in PAIRS if inks in (ORIGINAL, SWAP) else (12,):
            for signal in MASKS:
                yield inks, ref, signal, "".join(map(str, inks)) + f"/{ref}/{signal}"


def campaign(layouts):
    core = run_path(str(HERE / "acquire.py"))
    out = {}
    for key, layout in layouts.items():
        mount = core["BASE"]["mounting"](*map(int, key.split("/")), layout)
        recordings = {}
        for inks, ref, signal, name in cases():
            run, _chart = core["experiment"](
                mount, signal, ref, 1, 2, "open", source_inks=inks
            )
            recordings[name] = run
        out[key] = recordings
    return out


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"], ["--record"]):
        raise SystemExit("Use --acquire to repeat; --record creates a missing archive.")
    layouts = json.loads((HERE.parent / "layouts.json").read_text())
    archive = HERE / "source_swap.json.gz"
    if sys.argv[1:]:
        raw = json.dumps(
            campaign(layouts), sort_keys=True, separators=(",", ":")
        ).encode()
        if sys.argv[1] == "--record" and not archive.exists():
            with archive.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
    readings = json.loads(gzip.decompress(archive.read_bytes()))
    original = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(readings) == set(original) == set(layouts)
    for key, layout in layouts.items():
        level, shot = map(int, key.split("/"))
        name = "small.json.gz" if level == 1 else "books.json.gz"
        old = READ["OLD"]
        ring = json.loads(gzip.decompress((old["STATIC"] / name).read_bytes()))["sites"]
        path = [ring[i] for i in old["UPSTREAM"]["READ_PATHS"](name)[0]["far/0"][shot]]
        runs = readings[key]
        base = original[key]
        groups = defaultdict(lambda: defaultdict(set))
        assert len(runs) == 272
        for inks, ref, s, tag in cases():
            r = runs[tag]
            baseline = base["arms"][f"{s}/{ref}/1/2/open"]
            if inks == ORIGINAL:
                assert r == baseline
            assert r["prep"] == baseline["prep"] and r["clocks"] == baseline["clocks"]
            assert r["job"] == baseline["job"]
            for u, ws in r["books"].items():
                assert [v & 7 for v in bytes.fromhex(ws)] == [
                    v & 7 for v in bytes.fromhex(baseline["books"][u])
                ]
            assert (
                READ["inspect"](
                    r,
                    base["chart"],
                    layout,
                    ring,
                    path,
                    s,
                    ref,
                    1,
                    2,
                    "open",
                    source_inks=inks,
                )
                == s | 3
            )
            obs = json.dumps(
                [
                    r["books"][str(path[-1])],
                    r["books"][str(layout["witness"])],
                    r["pages"],
                    r["arriving_pages"],
                    r["clocks"],
                    r["job"],
                ]
            )
            groups[inks, ref][obs].add(s)
        distinct = 0
        for (inks, ref), values in groups.items():
            ambiguous = {frozenset(j) for j in values.values() if len(j) > 1}
            one = {frozenset((1, 2))}
            two = one | {frozenset((13, 14))}
            assert ambiguous in (one, two)
            if level == 1 or inks == SWAP:
                assert ambiguous == one
            if level == 202 and inks == ORIGINAL:
                assert ambiguous == two
            if ref == 12 and ambiguous == one:
                distinct += 1
        assert distinct == (24 if level == 1 else 16)
        print(
            f"{key}: {distinct}/24 ink placements distinguish ACD from BCD on the CD reference; the A/C source swap distinguishes them on all six."
        )


if __name__ == "__main__":
    main()
