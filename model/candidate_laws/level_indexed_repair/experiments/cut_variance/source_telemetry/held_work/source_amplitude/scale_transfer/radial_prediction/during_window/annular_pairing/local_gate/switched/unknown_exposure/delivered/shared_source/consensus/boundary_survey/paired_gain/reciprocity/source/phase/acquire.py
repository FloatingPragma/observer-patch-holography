"""Collect source-blind work readings on the already mounted annular bank."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SUPPORT = {4, 43}
PREPARATIONS = {
    "empty": [],
    "first": [4],
    "second": [43],
    "a": [4, 4, 4, 4, 4, 43, 43],
    "b": [43, 43, 43, 43, 43, 4, 4],
    "interleave": [4, 43, 4, 43, 4, 4, 4],
    "outside": [0],
    "matched96": [4] * 48 + [43] * 48,
    "alternate96": [4, 43] * 48,
    "three": [4] * 3,
}


def acquire():
    survey = run_path(str(HERE.parents[3] / "acquire.py"))
    rig = survey["rig"]
    region = next(row[2][8][0] for row in rig["cases"]() if row[0] == "1500/10/annulus")
    out = {}
    for arm, mask, bank, _, _, gates, _, _ in survey["prefix"]["prepared_frames"]():
        if arm != "annulus" or mask not in (10, 11):
            continue
        settings = PREPARATIONS | {"threeNeighbours": list(map(int, bank.near[4]))}
        for key, launches in settings.items():
            doses = Counter(launches)
            sample = survey["radial"]["reserve"](bank, doses)
            start = rig["point"](sample)
            rig["take"](sample, doses, limit=0)
            for source in launches:
                survey["move"](sample, {source: 1}, ring=region)
            words = rig["since"](sample, start)
            evidence = {h: tape for h, tape in words.items() if int(h) not in SUPPORT}
            for h, n in doses.items():
                assert sample.funding_log[h, int(start[h])][-1] == n
            assert set(map(int, evidence)).issubset(region | set(gates))
            out[f"{mask}/{key}"] = dict(words=evidence, grants=dict(doses))
        if mask == 11:
            break
    assert len(out) == 2 * (len(PREPARATIONS) + 1)
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Verified 22 source preparations with both source journals withheld.")
