"""Mount the three registrations on separate copies of the new continuation."""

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


def run(flip, reverse):
    _, original = LAB["C"]["equip"](63452, flip)
    prefix, cuts, tape = LAB["capture"](original, list(range(38)), CODE, reverse, False)
    registers = []
    for pair in PAIRS:
        replica, ids = LAB["LAB"]["register"](original, *pair)
        trial = LAB["capture"](replica, ids, CODE, reverse, True, pair, expanded=False)
        assert trial["cuts"] == cuts and trial["tape"] == tape
        registers.append(dict(pair=pair, columns=trial["columns"], digest=trial["digest"]))
    return dict(code=CODE, opening=prefix, cuts=cuts, tape=tape, registers=registers)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create the archive if missing")
    archive = HERE / "further.json.xz"
    write = parser.parse_args().record
    results = []
    for flip in (False, True):
        data = run(flip, False)
        assert data == run(flip, True)
        results.append(data)
        print(flip, len(CODE), flush=True)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    if write and not archive.exists():
        with archive.open("xb") as out:
            out.write(lzma.compress(raw))
    assert raw == lzma.decompress(archive.read_bytes())
    print(sha256(raw).hexdigest(), archive.stat().st_size)
