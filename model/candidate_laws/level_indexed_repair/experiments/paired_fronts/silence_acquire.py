"""Run the common-return and distant-source challenges to settlement."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE / "acquire.py"))
PLAN = runpy.run_path(str(HERE / "silence_mount.py"))


def collect(key, seed):
    data, base, _ = PLAN["M"]["read"](key)
    params = dict(base["options"], seed=seed, reverse_priority=seed == 2411)
    a = LAB["prepare"](**params)
    origin = base["origin"]
    arms = PLAN["mount"](base)
    roster = data["near"]
    assert all(a.near[u].tolist() == base["books"][str(u)][0] for u in roster)
    hands = a.hand.copy()
    for path, _ in arms:
        for sender, parent in zip(path, [origin]+path[:-1], strict=True):
            doors = a.near[sender].tolist()
            hands[sender] = (doors.index(parent)+1) % 3
    rows = []
    for subset in range(8):
        stock = a.stock.copy()
        stock[1::2] = a.active[1::2]
        for j, (path, _) in enumerate(arms):
            if subset & (1 << j):
                stock[path[-1]] -= 1
        for probe in ([-1, 0, 1, 2] if subset in (0, 7) else [-1]):
            sources = [path[1] for _, path in arms]
            if probe >= 0:
                sources.append(arms[probe][1][-1])
            mask = np.zeros_like(a.mask)
            for i, u in enumerate(sources):
                mask[u] = 1 << i
            trial = replace(a, hand=hands, stock=stock, sources=sources, mask=mask)
            bank = LAB["Settlement"](trial).advance()
            backwards = LAB["Settlement"](trial).advance(reverse=True)
            assert bank.settled and backwards.settled
            signature = bank.fingerprint()
            assert signature == backwards.fingerprint()
            digest = sha256(bank.tape & 63).hexdigest()
            books = [bank.words(u)[:72].tobytes().hex() for u in roster]
            rows.append([subset, probe, signature, digest, books])
            del bank, backwards
    return dict(law=LAB["VERSION"], options=params, origin=origin, arms=arms, rows=rows,
                priority=[a.priority[u].tolist() for u in roster], roster=roster)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    result = [collect(*case) for case in PLAN["settings"]()]
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "silence.json.gz"
    if args.record:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest(), target.stat().st_size)
