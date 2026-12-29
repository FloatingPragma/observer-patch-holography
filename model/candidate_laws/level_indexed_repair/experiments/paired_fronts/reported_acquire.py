"""Read the reference law's own credit reports on copies of the silent opening."""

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
from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration


def settle(a):
    bank = LAB["Settlement"](a).advance()
    reverse = LAB["Settlement"](a).advance(reverse=True)
    assert bank.settled and reverse.settled
    assert bank.fingerprint() == reverse.fingerprint()
    assert np.array_equal(bank.front, reverse.front)
    return bank


def observe(trial, parent, o, reporter):
    """Permute whole homes, including both lanes. Keep every contact and priority."""
    mesh, rename = registration(trial, o, reporter)
    assert mesh.bea == reporter
    bank = settle(mesh)
    assert np.array_equal(parent.credit, bank.credit[rename])
    assert np.array_equal(parent.debit, bank.debit[rename])
    for u in np.flatnonzero(trial.active):
        assert mesh.address(int(rename[u])) == trial.address(int(u))
        assert np.array_equal(parent.words(u), bank.words(rename[u]))
    assert min(bank.credit[0], bank.credit[mesh.bea]) >= 12
    return [int(reporter), bank.fingerprint(), bank.front[:, :12].tolist()]


def collect(key, seed):
    motion, base, _ = PLAN["M"]["read"](key)
    params = dict(base["options"], seed=seed, reverse_priority=seed == 2411)
    a = LAB["prepare"](**params)
    origin = base["origin"]
    arms = PLAN["extend_arms"](base)
    roster = motion["near"]
    hands = a.hand.copy()
    for path, (p, side, *_) in arms:
        for sender, parent in zip(path, [origin]+path[:-1], strict=True):
            hands[sender] = (a.near[sender].tolist().index(parent)+1) % 3
        hands[side] = a.near[side].tolist().index(p)
    rows = []
    for missing in (False, True):
        stock = a.stock.copy()
        stock[1::2] = a.active[1::2]
        if missing:
            for path, _ in arms:
                stock[path[-1]] -= 1
        for probe in range(3):
            sources = [path[1] for _, path in arms]+[arms[probe][1][-1]]
            mask = np.zeros_like(a.mask)
            mask[sources] = [1, 2, 4, 8]
            trial = replace(a, hand=hands, stock=stock, sources=sources, mask=mask)
            bank = settle(trial)
            logs = [bank.words(u)[:72].tobytes().hex() for u in roster]
            reporters = [path[2] for _, path in arms]+[arms[probe][0][2], arms[probe][1][-2]]
            reports = [observe(trial, bank, origin, r) for r in reporters]
            rows.append([missing, probe, bank.fingerprint(), logs, reports])
            del bank
    return dict(law=LAB["VERSION"], options=params, origin=origin, arms=arms, rows=rows,
                priority=[a.priority[u].tolist() for u in roster], roster=roster)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    result = []
    for case in PLAN["settings"]():
        result.append(collect(*case))
        print(case, flush=True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "reported.json.gz"
    if args.record:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest(), target.stat().st_size)
