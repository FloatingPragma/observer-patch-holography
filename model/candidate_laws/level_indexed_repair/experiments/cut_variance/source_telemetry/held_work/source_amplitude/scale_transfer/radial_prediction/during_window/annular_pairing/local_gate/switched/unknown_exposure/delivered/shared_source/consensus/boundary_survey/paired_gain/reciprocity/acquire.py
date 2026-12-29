"""One complete funded turn at every rim mouth, with independent held controls."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def acquire(survey):
    mount = run_path(str(survey / "acquire.py"))
    rig = mount["rig"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/baseline")
    rows, cycle = {}, {}
    for arm, mask, base, _, report, gates, _, sites in mount["prefix"][
        "prepared_frames"
    ]():
        if (arm, mask) not in (("baseline", 0), ("annulus", 10), ("annulus", 11)):
            continue
        for mode in ("open", "reverse", "shutter"):
            sources = sorted(gates, reverse=mode == "reverse")
            funds = {g: 3 for g in sources}
            bank = rig["radial"]["reserve"](base, funds)
            mark = rig["point"](bank)
            rig["take"](bank, funds, limit=0)
            assert all(bank.funding_log[h, int(mark[h])][-1] == 3 for h in funds)
            assert len(funds) == 40
            mount["move"](
                bank, funds, stop=62 if mode == "shutter" else None, ring=region
            )
            rows[f"{arm}/{mask}/{mode}"] = dict(
                words=rig["since"](bank, mark),
                starts={
                    str(h): list(map(int, base.sent[h])) for h in region | set(gates)
                },
                credits={str(h): int(base.credit[h]) for h in region | set(gates)},
                reportCredits=report["receiverCredits"],
            )
        for caller in (231, 233, 235):
            assert sum(n in region for n in sites[caller]["near"]) == 1
            bank = rig["radial"]["reserve"](base, {caller: 288})
            blocks = []
            for _ in range(2):
                mark = rig["point"](bank)
                rig["take"](bank, {caller: 144}, limit=0)
                assert bank.funding_log[caller, int(mark[caller])][-1] == 144
                mount["move"](bank, {caller: 144}, ring=region)
                blocks.append(rig["since"](bank, mark))
            cycle[f"{arm}/{mask}/{caller}"] = blocks
    assert len(rows) == len(cycle) == 9
    return {"balanced": rows, "cycle": cycle}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--survey", type=Path, default=HERE.parents[1])
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(
        acquire(args.survey.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    output = HERE / "books.json.gz"
    if args.record:
        output.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(output.read_bytes()) == data
    print("Replayed the nine complete-rim and nine individual mouth acquisitions.")
