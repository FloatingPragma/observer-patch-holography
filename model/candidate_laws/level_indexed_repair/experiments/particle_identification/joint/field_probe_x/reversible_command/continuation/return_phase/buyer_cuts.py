"""Interrogate the arrested flight without resetting any guide or pocket."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "buyer_run.py"))
CREW = R["CREW"]
N, W, P, Z = CREW
B = R["BUY"][W]
rig = R["RIG"]


def inquiries(cut, prior):
    out = {}
    for arm in ("intact", "withdrawn"):
        lab = R["clone"](cut)
        earlier = prior[arm]["prelude"]
        assert rig["snapshot"](lab) == earlier["before"]
        if arm == "withdrawn":
            (u,) = [u for u in CREW if lab.b.stock[lab.ids[u]] == 2]
            lab.park(u)
        for t in earlier["tickets"]:
            lab.command([lab.ids[t[0]]])
            assert lab.ticket(t[0]) == t
        assert rig["snapshot"](lab) == earlier["after"]
        assert all(lab.b.stock[lab.ids[u]] == 1 for u in (*CREW, B))
        out[arm] = {}
        for mode, active in (("stop", CREW), ("pay", (*CREW, B))):
            probe = R["clone"](lab)
            out[arm][mode] = [R["purchase"](probe, W, active) for _ in range(24)]
    return out


def main():
    def old(name):
        return json.loads(gzip.decompress((HERE.parent / name).read_bytes()))

    original, other = old("intact.json.gz"), old("fork.json.gz")
    data = {}
    for key in ("5/1", "6/-1"):
        width, sense = map(int, key.split("/"))
        saved = original[key]
        take = rig["FORK"]["catch"]
        primary, stops = take(width, sense, P, True, stop_numbers=(6, 7, 8))
        alternate, (before, after) = take(width, sense, Z, True, stop_numbers=(6, 8))
        assert json.loads(json.dumps([primary, alternate])) == [
            saved["flight"],
            saved["alternate"],
        ]
        data[key] = {
            name: inquiries(cut, saved["captures"][name])
            for name, cut in zip("WNPZ", (*stops, after), strict=True)
        }
        data[key]["WZ"] = inquiries(before, other[key]["Z"])
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "cuts.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Reproduced both interrogations at all five cuts on each mounting.")


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
