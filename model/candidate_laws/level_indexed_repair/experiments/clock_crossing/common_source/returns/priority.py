"""Cross the intake orders at emitters and relays on the same contacts."""

import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "release.py"))
API = LAB["LAB"]
MOUNT = run_path(str(HERE / "mount.py"))
RING = [0, 3, 6, 21, 22, 13, 14, 11, 18, 17, 4, 1, 2, 7, 8, 5]


def record(odd, even, reverse):
    opts = dict(level=0, seed=63451, placement=1, stock=1, reverse_priority=False)
    a = API["prepare"](**opts)
    a.stock[:38:2] += 3
    for i, u in enumerate(RING):
        pair = [RING[i-1], RING[(i+1) % len(RING)]]
        if (odd if u % 2 else even):
            pair.reverse()
        other, = set(a.priority[u])-set(pair)
        a.priority[u] = [*pair, other]
    bank = API["Settlement"](a).advance(reverse=reverse)
    assert bank.settled and (bank.stock[:38] == 1).all()
    d = dict(law=API["VERSION"], options=opts, extra=3, odd=odd, even=even,
             digest=bank.fingerprint(), sink=a.sink,
             names=[a.address(u) for u in range(38)],
             graph=a.near[:38].tolist(), intake=a.priority[:38].tolist(),
             tape=[bank.words(i).tobytes().hex() for i in range(38)])
    d["readers"] = [MOUNT["record"](d, u, v, reverse, a)
                    for i, v in enumerate(RING) if v % 2
                    for u in (RING[i-1], RING[(i+1) % len(RING)])]
    d["trials"] = LAB["probes"](bank, reverse, RING)
    return d


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    args = parser.parse_args()
    cases = []
    for odd, even in product((False, True), repeat=2):
        data = record(odd, even, False)
        assert data == record(odd, even, True)
        cases.append(data)
        print(odd, even, data["digest"], flush=True)
    raw = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "priority.json.xz"
    if args.record and not file.exists():
        with file.open("xb") as out:
            out.write(lzma.compress(raw, preset=4))
    assert raw == lzma.decompress(file.read_bytes())
    print(sha256(raw).hexdigest(), file.stat().st_size)
