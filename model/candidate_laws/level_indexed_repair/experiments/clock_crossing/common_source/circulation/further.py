"""Mount the clock registrations on separate copies of the new continuation."""

import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
CODE = "BBBAAABBABABAABBAAAABABBBAAABBAB"
PAIRS = (4, 19), (10, 17), (26, 19)


G = (2, 10, 11, 12, 13, 14, 15, 19, 28, 29, 30, 34)
RELAY = PAIRS+tuple((u, 17) if u % 2 == 0 else (4, u) for u in G if u not in (10, 19))


def run(flip, reverse, code, pairs):
    _, original = LAB["C"]["equip"](63452, flip)
    prefix, cuts, tape = LAB["capture"](original, list(range(38)), code, reverse, False)
    registers = []
    for pair in pairs:
        replica, ids = LAB["LAB"]["register"](original, *pair)
        trial = LAB["capture"](replica, ids, code, reverse, True, pair, expanded=False)
        assert trial["cuts"] == cuts and trial["tape"] == tape
        registers.append(dict(pair=pair, columns=trial["columns"], digest=trial["digest"]))
    return dict(code=code, opening=prefix, cuts=cuts, tape=tape, registers=registers)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create the archive if missing")
    parser.add_argument("--relay", action="store_true", help="test the two relay conventions")
    args = parser.parse_args()
    name, code, pairs = ("relay", "AAABABBB", RELAY) if args.relay else ("further", CODE, PAIRS)
    archive = HERE / (name+".json.xz")
    write = args.record
    results = []
    for flip in (False, True):
        data = run(flip, False, code, pairs)
        assert data == run(flip, True, code, pairs)
        results.append(data)
        print(flip, len(code), len(pairs), flush=True)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    if write and not archive.exists():
        with archive.open("xb") as out:
            out.write(lzma.compress(raw))
    assert raw == lzma.decompress(archive.read_bytes())
    print(sha256(raw).hexdigest(), archive.stat().st_size)
