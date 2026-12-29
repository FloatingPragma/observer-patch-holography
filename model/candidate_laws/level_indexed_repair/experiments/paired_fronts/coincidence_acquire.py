"""Reopen the measured contact books with two pairs of passive marks."""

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
M = runpy.run_path(str(HERE / "motion.py"))
CASES = (
    ("3", [2282, 2302], [2302, 2284, 2282, 2280]),
    ("202", [1120, 1334], [1116, 914, 1334, 1332]),
    ("3", [2274], [2272, 2198, 2274, 2230]),
    ("202", [1116], [1334, 1332, 1338, 920]),
)


def collect(key, withdrawals, marks):
    motion, base, _ = M["read"](key)
    a = LAB["prepare"](**base["options"])
    roster = motion["near"]
    for u in roster:
        assert a.near[u].tolist() == base["books"][str(u)][0]
        assert a.priority[u].tolist() == base["books"][str(u)][1]
    result = []
    for missing in (withdrawals, []):
        stock = a.stock.copy()
        stock[1::2] = a.active[1::2]
        stock[missing] -= 1
        mask = np.zeros_like(a.mask)
        mask[marks] = [1, 2, 4, 8]
        s = replace(a, sources=marks, stock=stock, mask=mask)
        bank = LAB["Settlement"](s).advance()
        other = LAB["Settlement"](s).advance(reverse=True)
        assert bank.settled and other.settled
        fingerprint = bank.fingerprint()
        assert fingerprint == other.fingerprint()
        result.append([missing, fingerprint, [bank.words(u)[:72].tobytes().hex() for u in roster]])
        del bank, other
    return dict(law=LAB["VERSION"], key=key, marks=marks, rows=result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    records = [collect(*case) for case in CASES]
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "coincidence.json.gz"
    if p.parse_args().record:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
