"""Run the registered calibration and recompute its scalar forecast before probing."""

import argparse
from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
INVERSE = run_path(str(HERE / "inverse.py"))
WORKERS = range(38)
INPUT = [6480*int(u in (21, 32, 22)) for u in WORKERS]
SETTINGS = tuple(product((63452, 63453), (False, True)))


def stage(bank, grants, reverse, ids):
    cuts = [len(bank.words(i)) for i in ids]
    supplied = {int(i): n for i, n in zip(ids, grants, strict=True) if n}
    bank = LAB["reserve"](bank, supplied)
    LAB["advance_reserved"](bank, supplied, reverse=reverse)
    assert bank.settled and not bank.remaining and (bank.stock[:38] == 1).all()
    words = [bank.words(i)[cut:].tobytes().hex() for i, cut in zip(ids, cuts, strict=True)]
    return bank, dict(tape=words, digest=bank.fingerprint())


def equip(seed, flip):
    options = dict(level=0, seed=seed, placement=1, stock=4, reverse_priority=flip)
    a = LAB["prepare"](**options)
    assert a.active[:38].all() and a.active.sum() == 38
    return options, a


def meter(words):
    turns = []
    for w in words:
        ports = bytes(x % 8 for x in bytes.fromhex(w))
        values = {ports.count(d) for d in range(3)}
        turns.append(values.pop())
        assert not values
    return turns


def start(seed, flip, reverse):
    opts, a = equip(seed, flip)
    cold = LAB["Settlement"](a).advance(reverse=reverse)
    assert cold.settled and (cold.stock[:38] == 1).all()
    prefix = dict(law=LAB["VERSION"], options=opts, names=[a.address(u) for u in WORKERS],
                  sink=a.sink, graph=a.near[:38].tolist(), intake=a.priority[:38].tolist(),
                  digest=cold.fingerprint(), tape=[cold.words(i).tobytes().hex() for i in WORKERS])
    bank, purchase = stage(cold, INPUT, reverse, WORKERS)
    return bank, dict(opening=prefix, purchase=purchase)


def save(name, value, record):
    raw = json.dumps(value, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / (name+".json.xz")
    if record and not file.exists():
        with file.open("xb") as out:
            out.write(lzma.compress(raw, preset=4))
    assert raw == lzma.decompress(file.read_bytes())
    print(name, sha256(raw).hexdigest(), file.stat().st_size, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create a missing archive")
    args = parser.parse_args()
    cases = []
    prediction = None
    for seed, flip in SETTINGS:
        _, case = start(seed, flip, False)
        assert case == start(seed, flip, True)[1]
        cases.append(case)
        turns = meter(case["purchase"]["tape"])
        result = INVERSE["forecast"](turns, INPUT)
        if prediction is None:
            prediction = result
            print("observed", turns, "unique", result["sizes"])
            print("totals", [sum(p["turns"]) for p in prediction["pulses"]])
        assert result == prediction
    save("calibration", cases, args.record)
    save("forecast", prediction, args.record)
