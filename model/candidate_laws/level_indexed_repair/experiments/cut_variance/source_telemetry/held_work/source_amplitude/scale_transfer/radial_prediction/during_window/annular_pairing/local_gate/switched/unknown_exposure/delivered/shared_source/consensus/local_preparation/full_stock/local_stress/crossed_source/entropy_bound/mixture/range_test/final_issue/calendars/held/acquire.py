"""Remount the six held probes and two known later controls with all participants' books."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
HOMES = (15, 30, 45, 66)


def run(base):
    clock = run_path(str(base / "acquire.py"))
    final = run_path(str(base / "final_issue/acquire.py"))
    law = next(p for p in base.parents if p.name == "level_indexed_repair")
    tools = clock["study"](law)
    _, relay, setup, rig, *_ = tools
    reserve = setup["radial"]["reserve"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    with gzip.open(relay["SURVEY"] / "books.json.gz", "rt") as file:
        survey = json.load(file)
    with gzip.open(base / "final_issue/books.json.gz", "rt") as file:
        held = json.load(file)
    with gzip.open(base / "range-books.json.gz", "rt") as file:
        controls = json.load(file)
    cases = {}
    for arm, m, source, _, _, _, _, _ in setup["prefix"]["prepared_frames"]():
        if (arm, m) not in (("annulus", 10), ("annulus", 11)):
            continue
        bank = reserve(source, {229: 288})
        mark = relay["fund"](bank, {229: 144})
        setup["move"](bank, {229: 144}, ring=region)
        first, second = survey[f"1500/{m}/annulus"]["calls"]["229/open"]
        assert rig["since"](bank, mark) == first
        mark = relay["fund"](bank, {229: 144})
        setup["move"](bank, {229: 3 * 45}, ring=region)
        point = rig["point"](bank)
        acts, last = final["turn"](bank, region)
        prior = held[str(m)]
        assert (
            last + 1 == prior["issueNumberInTurn"]
            and len(acts) == prior["totalIssuesInTurn"]
        )
        complete = reserve(bank, {})
        rig["pay"](complete, array("i", acts))
        retained = reserve(bank, {})
        rig["pay"](retained, array("i", acts[:last] + acts[last + 1 :]))
        assert rig["since"](complete, point) == prior["fullTurn"]
        assert rig["since"](retained, point) == prior["withheldTurn"]
        reference = reserve(complete, {})
        setup["move"](reference, {229: 6}, ring=region)
        assert rig["since"](reference, mark) == second
        for label, start in (
            ("93", bank),
            ("94", complete),
            ("hold", retained),
            ("96", reference),
        ):
            origins = {h: clock["origin"](start, h) for h in HOMES}
            reading = clock["run_probe"](start, False, True, tools)
            assert (
                reading["absorbed"] == 21
                and not reading["threeAt66"]
                and reading["grants"] == {26: 11, 144: 10}
            )
            words = reading["words"]
            if label == "96":
                assert (
                    words == controls[str(m)]["stages"]["after96"]["ordinary"]["words"]
                )
            else:
                check = prior["arms"][label]
                for h in (45, 66):
                    assert words[str(h)] == check["words"][str(h)]
            counters = {
                str(h): [
                    int(start.credit[h]),
                    int(start.credit[h] + start.debit[h]),
                    list(map(int, start.sent[h])),
                ]
                for h in map(int, words)
            }
            cases[f"{m}/{label}"] = dict(
                origins=origins, counters=counters, words=words
            )
        if m == 11:
            break
    assert len(cases) == 8
    return cases


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=HERE.parents[2])
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    data = json.dumps(
        run(a.source.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / "books.json.gz"
    if a.record:
        dest.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == data
    print("Verified all six held probes and the two enrolled full-tape controls.")
