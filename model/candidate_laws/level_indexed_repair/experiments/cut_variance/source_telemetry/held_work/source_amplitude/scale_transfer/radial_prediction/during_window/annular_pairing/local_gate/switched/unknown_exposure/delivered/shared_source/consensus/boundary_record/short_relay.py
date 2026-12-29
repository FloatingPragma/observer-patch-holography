"""Deliver the missing binary distinction directly from catcher 103 to catcher 93."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prefix = run_path(str(HERE.parent / "prefixes.py"))
rig = prefix["rig"]
PATH = (103, 72, 51, 30, 47, 26, 45, 66, 95, 126, 93)


def transmit(base, sites, first):
    """Send a binary symbol in the first frame. Its complement equalizes all door loads."""
    assert all(v in sites[h]["near"] for h, v in zip(PATH[:-1], PATH[1:], strict=True))
    bank = rig["radial"]["reserve"](base, {h: 12 for h in PATH})
    got, logs = [], []
    for phase, n in enumerate((first, 3 - first)):
        rig["take"](bank, {h: 10 if phase == 0 else 2 for h in PATH}, limit=0)
        mark = rig["point"](bank)
        for j, h in enumerate(PATH):
            if j:
                incoming = 3 + sites[h]["priority"].index(PATH[j - 1])
                n = sum(int(x) & 7 == incoming for x in bank.words(h)[mark[h] :])
            if h != 93:
                rig["pay"](bank, array("i", [h]) * (3 * n))
        got.append(n)
        logs.append(rig["since"](bank, mark))
    assert got == [first, 3 - first]
    return logs


def sample():
    cases = {}
    for _, arm, mask, bank, _, marks, _, _, sites in prefix["marked_frames"]():
        if arm != "annulus":
            continue
        left, right = marks[103]
        arrivals = bytes(bank.words(103)[left:right])
        assert all((w & 7) == 5 for w in arrivals) and len(arrivals) <= 1
        reading93 = int(bank.credit[93])
        true_code = 1 + len(arrivals)
        variants = {"report": true_code, "constant": 1}
        if mask == 2:
            variants["missing"] = 0
        cases[str(mask)] = {
            "credit93": reading93,
            "early103": arrivals.hex(),
            "frames": {mode: transmit(bank, sites, n) for mode, n in variants.items()},
        }
    assert len(cases) == 16
    return cases


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    payload = json.dumps(sample(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "short.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == payload
    print("Verified 16 source reports, 16 constant controls and one missing frame.")
