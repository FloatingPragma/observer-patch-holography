"""Enrol the local opening books and door ordinals before the post-survey probe."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHAIN = (4, 13, 15, 26, 30, 45, 47, 66, 103)


def acquire(base):
    relay = run_path(str(base.parent / "relay.py"))
    mount, rig = relay["mount"], relay["rig"]
    with gzip.open(relay["SURVEY"] / "books.json.gz", "rt") as f:
        surveyed = json.load(f)
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    out = {}
    for arm, m, bank, _, _, _, _, _ in mount["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        run = mount["radial"]["reserve"](bank, {229: 288})
        for j in range(2):
            start = relay["fund"](run, {229: 144})
            mount["move"](run, {229: 144}, ring=region)
            assert (
                rig["since"](run, start)
                == surveyed[f"1500/{m}/annulus"]["calls"]["229/open"][j]
            )
        out[m] = {}
        for h in CHAIN:
            near = run.near[h].tolist()
            priority = run.priority[h].tolist()
            out[m][h] = dict(
                credit=int(run.credit[h]),
                sent=run.sent[h].tolist(),
                near=near,
                priority=priority,
                inbound={
                    p: [
                        run.near[p].tolist().index(h),
                        int(run.sent[p, run.near[p].tolist().index(h)]),
                    ]
                    for p in priority
                },
            )
            if h in (30, 103):
                out[m][h].update(
                    words=bytes(run.words(h)).hex(),
                    funds=[
                        [v, list(g)]
                        for (u, v), g in sorted(run.funding_log.items())
                        if u == h
                    ],
                    opening=[
                        int(run.opening_stock[h]),
                        int(run.a.hand[h]),
                        int(run.a.mask[h]),
                    ],
                )
        if len(out) == 2:
            break
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=None)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    data = json.dumps(acquire(a.source or HERE.parents[3]), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "openings.json.gz"
    if a.record:
        target.write_bytes(gzip.compress(data, mtime=0))
    assert data == gzip.decompress(target.read_bytes())
    print("Verified the native local cuts after both 96-launch surveys.")
