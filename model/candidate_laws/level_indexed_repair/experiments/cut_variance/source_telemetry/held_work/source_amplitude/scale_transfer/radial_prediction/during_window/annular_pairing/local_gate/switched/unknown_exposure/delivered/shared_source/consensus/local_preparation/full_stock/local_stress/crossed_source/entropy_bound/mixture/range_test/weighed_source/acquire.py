"""Run the blind source assay and the later echo on one post-survey bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def acquire(base):
    clock = run_path(str(base / "acquire.py"))
    law = next(p for p in base.parents if p.name == "level_indexed_repair")
    tools = clock["study"](law)
    _, relay, setup, rig, *_ = tools
    reserve = setup["radial"]["reserve"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    with gzip.open(relay["SURVEY"] / "books.json.gz", "rt") as f:
        survey = json.load(f)
    with gzip.open(base / "range-books.json.gz", "rt") as f:
        old = json.load(f)
    records = {}
    for arm, m, src, _, _, _, _, _ in setup["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        bank = reserve(src, {229: 288})
        for j in range(2):
            s = relay["fund"](bank, {229: 144})
            setup["move"](bank, {229: 144}, ring=region)
            assert (
                rig["since"](bank, s)
                == survey[f"1500/{m}/annulus"]["calls"]["229/open"][j]
            )
        for code, h in (("off", None), ("a", 4), ("b", 43)):
            truth = {} if h is None else {h: 1}
            sample = reserve(bank, truth)
            start = rig["point"](sample)
            if truth:
                rig["take"](sample, truth, limit=0)
                setup["move"](sample, truth, ring=region)
                assert sample.funding_log[h, int(start[h])][-1] == 1
            # Meter data ends before the second instrument starts. Restrict it
            # before constructing the reader's packet.
            assay = {
                k: v
                for k, v in rig["since"](sample, start).items()
                if k not in ("4", "43")
            }
            echo = clock["run_probe"](sample, False, True, tools)
            assert (
                echo["absorbed"] == 21
                and echo["grants"] == {26: 11, 144: 10}
                and not echo["threeAt66"]
            )
            words = echo["words"]
            origins = {h: clock["origin"](sample, h) for h in (15, 30, 45, 66)}
            counters = {
                h: [
                    int(sample.credit[int(h)]),
                    int(sample.credit[int(h)] + sample.debit[int(h)]),
                    sample.sent[int(h)].tolist(),
                ]
                for h in words
            }
            if h is None:
                assert words == old[str(m)]["stages"]["after96"]["ordinary"]["words"]
            records[f"{m}/{code}"] = dict(
                assay=assay,
                challenge=truth,
                words=words,
                counters=counters,
                origins=origins,
            )
            print(m, code, flush=True)
        if len(records) == 6:
            break
    return records


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--base", type=Path, default=HERE.parent)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    raw = json.dumps(
        acquire(args.base.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    out = HERE / "books.json.gz"
    if args.record:
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
