"""Independently illuminate the same forty receivers at fixed dose from the interior rim."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
mount = run_path(str(HERE.parent / "acquire.py"))
rig = mount["rig"]


def run():
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/baseline")
    arm, mask, bank, _, report, gates, _, sites = next(
        v
        for v in mount["prefix"]["prepared_frames"]()
        if v[0] == "baseline" and v[1] == 0
    )
    sources = sorted(h for h in region if set(sites[h]["near"]) & set(gates))
    assert not set(sources) & {4, 43}
    original = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )["1500/0/baseline"]
    assert report["receiverCredits"] == original["reportCredits"]
    for h in region | set(gates):
        assert int(bank.sent[h, 0]) == original["startOrdinals"][str(h)][0]
        assert int(bank.credit[h]) == original["startCredits"][str(h)]
    calls = {}
    for h in sources:
        trial = rig["radial"]["reserve"](bank, {h: 96})
        blocks = []
        for _ in range(2):
            start = rig["point"](trial)
            rig["take"](trial, {h: 48}, limit=0)
            assert trial.funding_log[h, int(start[h])][-1] == 48
            mount["move"](trial, {h: 48}, ring=region)
            blocks.append(rig["since"](trial, start))
        calls[h] = blocks
    return {"sourceCredits": report["receiverCredits"], "words": calls}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "rim-books.json.gz"
    if opts.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Replayed two 48-pulse blocks from each interior rim source on baseline placement 0."
    )
