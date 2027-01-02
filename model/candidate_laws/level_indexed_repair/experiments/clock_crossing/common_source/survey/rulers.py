"""Mount all 49 sender and relay pairs without the calibration purchase."""

import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "collect.py"))
C = LAB["C"]
K = LAB["LAB"]
PAIRS = tuple(product((2, 4, 6, 22, 0, 34, 8), (1, 5, 19, 33, 11, 25, 15)))


def capture(a, ids, grants, reverse):
    cold = K["Settlement"](a).advance(reverse=reverse)
    assert cold.settled and (cold.stock[:38] == 1).all()
    prefix = dict(tape=[cold.words(i).tobytes().hex() for i in ids], digest=cold.fingerprint())
    bank, pulse = C["stage"](cold, grants, reverse, ids)
    return prefix, pulse, bank


def run(flip, reverse, grants):
    opts, a = C["equip"](63456, flip)
    opening, paid, _ = capture(a, list(C["WORKERS"]), grants, reverse)
    registrations = []
    for u, v in PAIRS:
        replica, ids = LAB["register"](a, u, v)
        start, trial, bank = capture(replica, ids, grants, reverse)
        assert opening["tape"] == start["tape"] and paid["tape"] == trial["tape"]
        cols = [bank.front[j, :LAB["measured"](bank.words(ids[h]).tobytes())].tolist()
                for j, h in enumerate((u, v))]
        registrations.append(dict(pair=[u, v], columns=cols, digest=trial["digest"]))
    return dict(law=K["VERSION"], options=opts, names=[a.address(u) for u in C["WORKERS"]],
                graph=a.near[:38].tolist(), sink=a.sink, intake=a.priority[:38].tolist(),
                opening=opening, paid=paid, registers=registrations)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create archive if missing")
    write = parser.parse_args().record
    plan = json.loads(lzma.decompress((HERE / "forecast.json.xz").read_bytes()))
    data = []
    for flip in (False, True):
        inputs = plan["pulses"][1]["grants"]
        trial = run(flip, False, inputs)
        assert trial == run(flip, True, inputs)
        data.append(trial)
        print(flip, len(trial["registers"]), flush=True)
    file = HERE / "rulers.json.xz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if write and not file.exists():
        with file.open("xb") as out:
            out.write(lzma.compress(raw))
    assert raw == lzma.decompress(file.read_bytes())
    print(sha256(raw).hexdigest(), file.stat().st_size)
