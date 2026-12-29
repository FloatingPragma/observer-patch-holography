"""Hold the measured one-unit source fixed and vary its enrolled survey cut."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def run(base):
    clock = run_path(str(base / "acquire.py"))
    final = run_path(str(base / "final_issue/acquire.py"))
    law = next(p for p in base.parents if p.name == "level_indexed_repair")
    tools = clock["study"](law)
    _, relay, mount, rig, *_ = tools
    reserve = mount["radial"]["reserve"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    previous = load(base / "final_issue/books.json.gz")
    survey = load(relay["SURVEY"] / "books.json.gz")
    rows = {}
    for arm, m, prep, _, _, _, _, _ in mount["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        bank = reserve(prep, {229: 288})
        first, second = survey[f"1500/{m}/annulus"]["calls"]["229/open"]
        start = relay["fund"](bank, {229: 144})
        mount["move"](bank, {229: 144}, ring=region)
        assert rig["since"](bank, start) == first
        start = relay["fund"](bank, {229: 144})
        mount["move"](bank, {229: 135}, ring=region)
        assert all(
            second[h].startswith(t) for h, t in rig["since"](bank, start).items()
        )
        mark = rig["point"](bank)
        ordinals, last = final["turn"](bank, region)
        reference = previous[str(m)]
        assert (
            len(ordinals) == reference["totalIssuesInTurn"]
            and last + 1 == reference["issueNumberInTurn"]
        )
        paid = reserve(bank, {})
        rig["pay"](paid, array("i", ordinals))
        held = reserve(bank, {})
        rig["pay"](held, array("i", ordinals[:last] + ordinals[last + 1 :]))
        assert rig["since"](paid, mark) == reference["fullTurn"]
        assert rig["since"](held, mark) == reference["withheldTurn"]
        for label, stage in (("93", bank), ("94", paid), ("hold", held)):
            for h in (4, 43):
                sample = reserve(stage, {h: 1})
                s = rig["point"](sample)
                rig["take"](sample, {h: 1}, limit=0)
                mount["move"](sample, {h: 1}, ring=region)
                assert sample.funding_log[h, int(s[h])][-1] == 1
                assay = {
                    k: w
                    for k, w in rig["since"](sample, s).items()
                    if k not in ("4", "43")
                }
                echo = clock["run_probe"](sample, False, True, tools)
                assert (
                    echo["absorbed"] == 21
                    and echo["grants"] == {26: 11, 144: 10}
                    and not echo["threeAt66"]
                )
                words = echo["words"]
                counters = {
                    k: [
                        int(sample.credit[int(k)]),
                        int(sample.credit[int(k)] + sample.debit[int(k)]),
                        sample.sent[int(k)].tolist(),
                    ]
                    for k in words
                }
                # Each named recipient counts its own earlier receipts from the chosen peer.
                # This still identifies B if 43 later withholds its book.
                receipt_starts = {}
                for k, peer in ((45, 26), (66, 43)):
                    op = 3 + sample.priority[k].tolist().index(peer)
                    receipt_starts[k] = int(((sample.words(k) & 7) == op).sum())
                    assert (
                        receipt_starts[k]
                        == clock["origin"](sample, k)["peerSent"][peer]
                    )
                rows[f"{m}/{label}/{h}"] = dict(
                    assay=assay,
                    challenge={h: 1},
                    counters=counters,
                    receiptStarts=receipt_starts,
                    words=words,
                )
                print(m, label, h, flush=True)
        if len(rows) == 12:
            break
    assert len(rows) == 12
    return rows


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--base", type=Path)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    data = json.dumps(
        run((a.base or HERE.parents[1]).resolve()),
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    out = HERE / "books.json.gz"
    if a.record:
        out.write_bytes(gzip.compress(data, mtime=0))
    assert out.read_bytes() and data == gzip.decompress(out.read_bytes())
    print(
        "Verified twelve held placements, one blind source unit then one continuing probe per case."
    )
