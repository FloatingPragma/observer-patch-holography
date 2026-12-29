"""Time two identified exchanges at each paid prefix of caller 229's 94th turn."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def prefixes(fin):
    old = run_path(str(fin.parent / "acquire.py"))
    final = run_path(str(fin / "acquire.py"))
    law = next(p for p in fin.resolve().parents if p.name == "level_indexed_repair")
    tools = old["study"](law)
    _, relay, setup, rig, fields, *_ = tools
    region = next(t for t in rig["cases"]() if t[0] == "1500/0/annulus")[2][8][0]
    with gzip.open(relay["SURVEY"] / "books.json.gz", "rt") as f:
        archive = json.load(f)
    captured = set()
    for arm, m, base, _, _, _, _, _ in setup["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        row = archive[f"1500/{m}/annulus"]["calls"]["229/open"]
        bank = setup["radial"]["reserve"](base, {229: 288})
        s = relay["fund"](bank, {229: 144})
        setup["move"](bank, {229: 144}, ring=region)
        assert rig["since"](bank, s) == row[0]
        s = relay["fund"](bank, {229: 144})
        setup["move"](bank, {229: 3 * (93 - 48)}, ring=region)
        script, marked = final["turn"](bank, region)
        for j, h in enumerate([None, *script]):
            ticket = None
            if h is not None:
                k = int(bank.hand[h])
                v = int(bank.near[h, k])
                before = int(bank.credit[h])
                old_send = int(bank.sent[h, k])
                old_receipt = int(bank.credit[v]) if v != bank.a.sink else None
                src = int(bank.debit[h] + bank.credit[h])
                dest = int(bank.debit[v] + bank.credit[v]) if v != bank.a.sink else None
                rig["pay"](bank, array("i", [h]))
                target = int(bank.sent[h, k])
                assert target == old_send + 1
                issue = int(bank.words(h)[src])
                if dest is None:
                    entry = None
                    assert v == bank.a.sink
                else:
                    entry = [v, int(bank.credit[v]), int(bank.words(v)[dest])]
                    assert entry[1] == old_receipt + 1 and issue >> 3 == entry[2] >> 3
                assert issue & 7 == k
                ticket = dict(sender=[h, k, target, before, issue], recipient=entry)
            yield m, j, ticket, bank, old, tools, len(script), marked + 1
        assert all(
            row[1][h].startswith(word) for h, word in rig["since"](bank, s).items()
        )
        captured.add(m)
        if captured == {10, 11}:
            break


def acquire(fin):
    bundle = {}
    for m, j, ticket, bank, old, tools, length, marked in prefixes(fin):
        start = {u: old["origin"](bank, u) for u in (45, 66)}
        obs = old["run_probe"](bank, False, True, tools)
        assert obs["absorbed"] == 21 and not obs["threeAt66"]
        row = bundle.setdefault(m, dict(marked=marked, prefixes=[]))
        row["prefixes"].append(
            dict(
                contact=ticket,
                origins=start,
                words={str(h): obs["words"].get(str(h), "") for h in start},
            )
        )
        if j % 12 == 0:
            print(m, j, length, flush=True)
    return bundle


if __name__ == "__main__":
    args = ArgumentParser(description=__doc__)
    args.add_argument("--parent", type=Path, default=HERE.parent)
    args.add_argument("--record", action="store_true")
    opt = args.parse_args()
    if not __debug__:
        args.error("Enable assertions.")
    target = HERE / "books.json.gz"
    raw = json.dumps(
        acquire(opt.parent.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    if opt.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
