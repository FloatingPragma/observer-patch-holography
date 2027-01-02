"""Continue seed 63446 to compare directional work round a closed route."""

import argparse
from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
STEPS = (2, 7, 8, 25, 32, 21, 22, 13)
RELEASE = run_path(str(HERE / "release.py"))
LAB = RELEASE["LAB"]


def extend(first, reverse):
    a = LAB["prepare"](**first["options"])
    a.stock[:38:2] += 3
    bank = LAB["Settlement"](a).advance(reverse=reverse)
    assert bank.settled and bank.fingerprint() == first["digest"]
    assert [bank.words(i).tobytes().hex() for i in range(38)] == first["tape"]
    return RELEASE["probes"](bank, reverse, STEPS)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    args = parser.parse_args()
    base = json.loads(lzma.decompress((HERE / "returns.json.xz").read_bytes()))[2]
    assert base["options"]["seed"] == 63446 and not base["options"]["reverse_priority"]
    results = extend(base, False)
    assert results == extend(base, True)
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "cycle.json.xz"
    if args.record and not file.exists():
        with file.open("xb") as out:
            out.write(lzma.compress(raw, preset=4))
    assert raw == lzma.decompress(file.read_bytes())
    print(sha256(raw).hexdigest(), file.stat().st_size)
